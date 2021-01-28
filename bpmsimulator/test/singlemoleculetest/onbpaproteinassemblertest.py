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
        self.expected_protein_files = {'itpfiles': [self.expected_forcefield_itp, self.expected_itp],
                                       'ndx': self.expected_ndx,
                                       'pdb': self.expected_pdb,
                                       'top':self.expected_top}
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
        filename_data = onebpaassembler.assemble_gromacs_onebpa_protein(self.example_file,
                                                                         self.potentials,
                                                                         top_filename="nup49chain.top")
        expected_keys = [
                         'bonded_potential_files',
                         'mdp_files',
                         'nonbonded_potential_file',
                         'protein_inf_files',
                         'system']
        self.assertListEqual(expected_keys, sorted(filename_data.keys()))
        
        self.assertIsInstance(filename_data["nonbonded_potential_file"], str)
        self.assertEqual(18, len(filename_data["bonded_potential_files"]))
        self.assertIsInstance(filename_data["mdp_files"], dict)
        
        actual_protein_data = filename_data['protein_inf_files']
        for file_type, actual_filename in actual_protein_data.items():
            with self.subTest(filetype=file_type):
                if file_type == "itpfiles":
                    for index, actual_file in enumerate(actual_filename):
                        with open(self.expected_protein_files[file_type][index], "r") as exp_file:
                            expected_contents = exp_file.read()
                            with open(actual_file, "r") as act_file:
                                actual_contents = act_file.read()
                                self.assertMultiLineEqual(expected_contents, actual_contents)
                        
                else:
                    with open(self.expected_protein_files[file_type], "r") as exp_file:
                        expected_contents = exp_file.read()
                        with open(actual_filename, "r") as act_file:
                            actual_contents = act_file.read()
                            self.assertMultiLineEqual(expected_contents, actual_contents)
        
        with open(self.actual_nonbonded, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_nonbonded, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

        
        