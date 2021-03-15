# -*- coding: utf-8 -*-
"""
Script containing singlemolrunner test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import copy
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaassembler
import bpmsimulator.gromacs.singlemolrunner as singlemolrunner
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class SingleMolRunnerTestCase(unittest.TestCase):
    """Test case for single mol runner"""
    def setUp(self):
        """Set up for tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (parent_directory / "resources/Nup49_lowcharge.txt").absolute().as_posix()
        self.expected_pdb = (parent_directory / "resources/Nup49_lowcharge.pdb").absolute().as_posix()
        self.expected_itp = (parent_directory / "resources/Nup49_lowcharge.itp").absolute().as_posix()
        self.expected_ndx = (parent_directory / "resources/Nup49_lowcharge.ndx").absolute().as_posix()
        self.expected_forcefield_itp = (parent_directory / "resources/1bpaforcefield.itp").absolute().as_posix()
        self.expected_top = (parent_directory / "resources/Nup49_lowcharge.top").absolute().as_posix()
        self.actual_forcefield_itp = "forcefield.itp"
        self.expected_protein_files = {'itp': self.expected_itp,
                                       'ndx': self.expected_ndx,
                                       'pdb': self.expected_pdb}
        self.actual_pdb = "Nup49_lowcharge.pdb"
        self.actual_itp = "Nup49_lowcharge.itp"
        self.actual_ndx = "Nup49_lowcharge.ndx"
        self.actual_top_file = "nup49chain.top"
        self.actual_nonbonded = "nonbondedtable.xvg"
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB": OnebpaCoulombPotential(150.0, 300),
                             "DISPERSION":OnebpaDispersionPotential()}
        self.protein_dict = onebpaassembler.assemble_gromacs_onebpa_protein(self.example_file,
                                                                            copy.deepcopy(self.potentials),
                                                                            top_filename=self.actual_top_file)
        self.produced_files = [self.actual_pdb, self.actual_itp, self.actual_ndx,
                               self.actual_top_file, self.actual_forcefield_itp,
                               self.actual_nonbonded]
        
        self.expected_command_dict = {
            "editconf": ['gmx', 'editconf', '-f', 'Nup49_lowcharge.pdb',
                             '-o', 'Nup49_lowchargebox.pdb', 
                             "-c", "-pbc","-bt", "cubic", '-box', "33",
                             "33", "33", '-center', "16.5", "16.5", "16.5",],
            "em_grompp": ['gmx', 'grompp', '-f', self.protein_dict["mdp_files"]["EM"],
                             '-c', 'Nup49_lowchargebox.pdb', '-p', 'nup49chain.top',
                             '-n', 'Nup49_lowcharge.ndx', '-o', 'Nup49_lowcharge_EM.tpr',
                             '-maxwarn', "4"],
            "em_mdrun": ['gmx', 'mdrun', '-s', 'Nup49_lowcharge_EM.tpr', '-o',
                         'Nup49_lowcharge_EM.trr', '-c', 'Nup49_lowcharge_EM.pdb',
                         '-g', 'Nup49_lowcharge_EM.log', '-e', 'Nup49_lowcharge_EM.edr',
                         '-v','-table', self.protein_dict["nonbonded_potential_file"],
                         "-tableb", *self.protein_dict["bonded_potential_files"],
                         '-maxh', "0.5"],
            "eq_grompp": ['gmx', 'grompp', '-f', self.protein_dict["mdp_files"]["EQ"],
                             '-c', 'Nup49_lowcharge_EM.pdb', '-p', 'nup49chain.top',
                             '-n', 'Nup49_lowcharge.ndx', '-o', 'Nup49_lowcharge_EQ.tpr',
                             '-maxwarn', "4"],
            "eq_mdrun": ['gmx', 'mdrun', '-s', 'Nup49_lowcharge_EQ.tpr', '-o',
                         'Nup49_lowcharge_EQ.trr', '-c', 'Nup49_lowcharge_EQ.pdb',
                         '-g', 'Nup49_lowcharge_EQ.log', '-e', 'Nup49_lowcharge_EQ.edr',
                         '-v','-table', self.protein_dict["nonbonded_potential_file"],
                         "-tableb", *self.protein_dict["bonded_potential_files"],
                         '-maxh', "0.5"],
            "md_grompp": ['gmx', 'grompp', '-f', self.protein_dict["mdp_files"]["MD"],
                             '-c', 'Nup49_lowcharge_EQ.pdb', '-p', 'nup49chain.top',
                             '-n', 'Nup49_lowcharge.ndx', '-o', 'Nup49_lowcharge_MD.tpr',
                             '-maxwarn', "4"],
            "md_mdrun": ['gmx', 'mdrun', '-s', 'Nup49_lowcharge_MD.tpr', '-o',
                         'Nup49_lowcharge_MD.trr', '-c', 'Nup49_lowcharge_MD.pdb',
                         '-g', 'Nup49_lowcharge_MD.log', '-e', 'Nup49_lowcharge_MD.edr',
                         '-v','-table', self.protein_dict["nonbonded_potential_file"],
                         "-tableb", *self.protein_dict["bonded_potential_files"]],
            }
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        for filename in self.produced_files:
            if os.path.isfile(filename):
                os.remove(filename)
                
    def test_create_full_commands_from_input_structure(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_dict = singlemolrunner.create_full_commands_from_input_structure(self.example_file,
                                                                                "AAstring",
                                                                                top_filename=self.actual_top_file)
        self.assertDictEqual(self.expected_command_dict, actual_dict)
    def test_create_full_gromacs_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_dict = singlemolrunner.create_full_gromacs_commands(self.protein_dict)
        self.assertDictEqual(self.expected_command_dict, actual_dict)
    def test_create_edit_conf_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["editconf"]
        actual_commands = singlemolrunner.create_edit_conf_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)
    def test_create_em_grompp_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["em_grompp"]
        actual_commands = singlemolrunner.create_em_grompp_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)
    def test_create_em_mdrun_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["em_mdrun"]
        actual_commands = singlemolrunner.create_em_mdrun_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)
    def test_create_eq_grompp_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["eq_grompp"]
        actual_commands = singlemolrunner.create_eq_grompp_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)
    def test_create_eq_mdrun_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["eq_mdrun"]
        actual_commands = singlemolrunner.create_eq_mdrun_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)
    def test_create_md_grompp_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["md_grompp"]
        actual_commands = singlemolrunner.create_md_grompp_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)
    def test_create_md_mdrun_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["md_mdrun"]
        actual_commands = singlemolrunner.create_md_mdrun_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)
    def test_create_new_filename(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_filename = 'Nup49_lowchargebox.pdb'
        actual_filename = singlemolrunner.create_new_filename('Nup49_lowcharge.pdb',
                                                              ".pdb", "box.pdb")
        self.assertEqual(expected_filename, actual_filename)
