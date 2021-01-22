# -*- coding: utf-8 -*-
"""
Script containing 1BPA proteinassembler test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaassembler
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential
from bpmsimulator.classes.periodboundary import PeriodicBoundary, Vec3
from simtk.unit import Quantity, nanometer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaProteinAssemblerTestCase(unittest.TestCase):
    """onebpaproteinassembler Test case"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (parent_directory / "resources/Nup49_lowcharge.txt").absolute().as_posix()
        self.expected_pdb = (parent_directory / "resources/Nup49_lowcharge.pdb").absolute().as_posix()
        self.expected_itp = (parent_directory / "resources/Nup49_lowcharge.itp").absolute().as_posix()
        self.expected_ndx = (parent_directory / "resources/Nup49_lowcharge.ndx").absolute().as_posix()
        self.expected_forcefield_itp = (parent_directory / "resources/onebpaforcefield.itp").absolute().as_posix()
        self.expected_top = (parent_directory / "resources/Nup49_lowcharge.top").absolute().as_posix()
        self.expected_nonbonded = (parent_directory / "resources/onbpanonbonded.xvg").absolute().as_posix()
        self.actual_forcefield_itp = "forcefield.itp"
        self.actual_nonbonded = "nonbondedtable.xvg"
        self.expected_protein_files = {'itp': self.expected_itp,
                                       'ndx': self.expected_ndx,
                                       'pdb': self.expected_pdb}
        self.actual_pdb = "Nup49_lowcharge.pdb"
        self.actual_itp = "Nup49_lowcharge.itp"
        self.actual_ndx = "Nup49_lowcharge.ndx"
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB": OnebpaCoulombPotential(150.0, 300),
                             "DISPERSION":OnebpaDispersionPotential()}
        self.protein = onebpaassembler.onebpagen.generate_protein_from_residue_list_file(self.example_file, self.potentials)
        self.actual_top_file = "nup49chain.top"
        self.produced_files = [self.actual_pdb, self.actual_itp, self.actual_ndx,
                               self.actual_top_file, self.actual_forcefield_itp,
                               self.actual_nonbonded]
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        for filename in self.produced_files:
            if os.path.isfile(filename):
                os.remove(filename)
    def test_assemble_openmm_protein(self):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        actual_filename, system = onebpaassembler.assemble_openmm_protein(self.example_file,
                                                                          self.potentials)
        with open(self.expected_protein_files["pdb"], "r") as exp_file:
            expected_contents = exp_file.read()
            with open(actual_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        actual_topology = system.topology
        self.assertEqual(251, len(list(actual_topology.residues())))
        self.assertEqual(251, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(250, len(list(actual_topology.bonds())))
        openmm_system = system.openmmsystem
        self.assertEqual(251, openmm_system.getNumParticles())
        self.assertEqual(5, openmm_system.getNumForces())
        expected_box_vectors = [Quantity(value=Vec3(x=33.0, y=0.0, z=0.0), unit=nanometer),
                                Quantity(value=Vec3(x=0.0, y=33.0, z=0.0), unit=nanometer),
                                Quantity(value=Vec3(x=0.0, y=0.0, z=33.0), unit=nanometer)]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
    
    def test_assemble_gromacs_onebpa_protein(self):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        assembled_dict = onebpaassembler.assemble_gromacs_onebpa_protein(self.example_file,
                                                                         self.potentials,
                                                                         top_filename="nup49chain.top")
        expected_keys = ['bead_itp',
                         'bonded_potential_files',
                         'mdp_files',
                         'nonbonded_potential_file',
                         'protein',
                         'protein_inf_files',
                         'top_file']
        self.assertListEqual(expected_keys, sorted(assembled_dict.keys()))
        
        self.assertIsInstance(assembled_dict["nonbonded_potential_file"], str)
        self.assertEqual(18, len(assembled_dict["bonded_potential_files"]))
        self.assertIsInstance(assembled_dict["mdp_files"], dict)
        
        protein_filenames = assembled_dict["protein_inf_files"]
        for file_type, actual_filename in protein_filenames.items():
            with self.subTest(filetype=file_type):
                with open(self.expected_protein_files[file_type], "r") as exp_file:
                    expected_contents = exp_file.read()
                    with open(actual_filename, "r") as act_file:
                        actual_contents = act_file.read()
                        self.assertMultiLineEqual(expected_contents, actual_contents)
        
        with open(self.expected_forcefield_itp, "r") as exp_itp:
            expected_contents = exp_itp.read()
            with open(assembled_dict['bead_itp'], "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        
        with open(self.expected_top, "r") as exp_top:
            expected_contents = exp_top.read()
            with open(assembled_dict['top_file'], "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        
        with open(self.actual_nonbonded, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_nonbonded, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        
    def test_create_protein_information_files(self):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        actual_filenames = onebpaassembler.create_protein_information_files(self.protein)
        for file_type, actual_filename in actual_filenames.items():
            with self.subTest(filetype=file_type):
                with open(self.expected_protein_files[file_type], "r") as exp_file:
                    expected_contents = exp_file.read()
                    with open(actual_filename, "r") as act_file:
                        actual_contents = act_file.read()
                        self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_protein_inf_filenames(self):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        expected_filenames = {'itp': 'Nup49_lowcharge.itp',
                              'ndx': 'Nup49_lowcharge.ndx',
                              'pdb': 'Nup49_lowcharge.pdb'}
        actual_filenames = onebpaassembler.create_protein_inf_filenames(self.protein)
        self.assertDictEqual(expected_filenames, actual_filenames)
    def test_create_bead_forcefield_itp(self):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        actual_file = onebpaassembler.create_bead_forcefield_itp(self.actual_forcefield_itp)
        with open(self.expected_forcefield_itp, "r") as exp_itp:
            expected_contents = exp_itp.read()
            with open(actual_file, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_top_file(self):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        actual_top_file = onebpaassembler.create_top_file(self.protein, self.actual_top_file, protein_itp=self.actual_itp)
        with open(self.expected_top, "r") as exp_top:
            expected_contents = exp_top.read()
            with open(actual_top_file, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_get_gromacs_files(self):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        gromacs_files = onebpaassembler.get_gromacs_files(self.actual_nonbonded)
        self.assertListEqual(["bonded_potential_files",
                              "mdp_files",
                              "nonbonded_potential_file",
            ], sorted(gromacs_files.keys()))
        self.assertIsInstance(gromacs_files["nonbonded_potential_file"], str)
        with open(self.actual_nonbonded, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_nonbonded, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        self.assertEqual(18, len(gromacs_files["bonded_potential_files"]))
        self.assertIsInstance(gromacs_files["mdp_files"], dict)
        
        