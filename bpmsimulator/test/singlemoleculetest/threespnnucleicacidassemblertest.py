# -*- coding: utf-8 -*-
"""
Script containing 3SPN nucleic acid assembler test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import bpmsimulator.singlemolecule.threespnnucleicacidassembler as threespnassembler
from bpmsimulator.classes.potential.threespn.threespnbondedpotential import ThreeSPNBondedPotential
from bpmsimulator.classes.potential.threespn.threespnanglepotential import ThreeSPNAngulePotential
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import ThreeSPNDihedralPotential


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreeSPNNucleicAcidAssemblerTestCase(unittest.TestCase):
    """ThreeSPNNucleicAcidAssembler test case."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (parent_directory / "resources/polyA10.txt").absolute().as_posix()
        self.expected_pdb = (parent_directory / "resources/polyA10.pdb").absolute().as_posix()
        self.expected_itp = (parent_directory / "resources/polyA10.itp").absolute().as_posix()
        self.expected_ndx = (parent_directory / "resources/polyA10.ndx").absolute().as_posix()
        self.expected_forcefield_itp = (parent_directory / "resources/threespnforcefield.itp").absolute().as_posix()
        self.expected_top = (parent_directory / "resources/polyA10.top").absolute().as_posix()
        self.expected_nonbonded = (parent_directory / "resources/threespnnonbonded.xvg").absolute().as_posix()
        
        self.expected_protein_files = {'itpfiles': [self.expected_forcefield_itp, self.expected_itp],
                                       'ndx': self.expected_ndx,
                                       'pdb': self.expected_pdb,
                                       'top':self.expected_top}
        self.actual_forcefield_itp = "forcefield.itp"
        self.actual_nonbonded = "nonbondedtable.xvg"
        self.actual_pdb = "polyA10.pdb"
        self.actual_itp = "polyA10.itp"
        self.actual_ndx = "polyA10.ndx"
        self.actual_top_file = "polyA10.top"

        self.potentials = {"BONDING":ThreeSPNBondedPotential(),
                           "ANGULAR":ThreeSPNAngulePotential(),
                           "DIHEDRAL":ThreeSPNDihedralPotential()
                           }
        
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

    def test_assemble_gromacs_nucleic_acid(self):
        """Test expected information is generated

        Returns
        -------
        None.

        """
        filename_data = threespnassembler.assemble_gromacs_nucleic_acid(self.example_file, self.potentials,
                                                                        top_filename=self.actual_top_file)
        expected_keys = [
                         'bonded_potential_files',
                         'mdp_files',
                         'nonbonded_potential_file',
                         'system',
                         'system_inf_files',
                         ]
        self.assertListEqual(expected_keys, sorted(filename_data.keys()))
        
        self.assertIsInstance(filename_data["nonbonded_potential_file"], str)
        self.assertEqual(8, len(filename_data["bonded_potential_files"]))
        self.assertIsInstance(filename_data["mdp_files"], dict)
        
        actual_molecule_data = filename_data['system_inf_files']
        for file_type, actual_filename in actual_molecule_data.items():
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
        