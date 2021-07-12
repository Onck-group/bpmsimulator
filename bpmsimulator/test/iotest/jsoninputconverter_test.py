# -*- coding: utf-8 -*-
"""
Script containing test case for converting to JSON input files.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import sys
import pathlib
import unittest
import bpmsimulator.io.jsoninputconverter as jsoninputconverter

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class JSONInputConverterTestCase(unittest.TestCase):
    """Test case for jsoninputreader module methods."""
    def setUp(self):
        """Set up before test.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_protein_file = (parent_directory / "resources/onebpa/Nup49start.txt").absolute().as_posix()
        self.example_system_json_file = (parent_directory / "resources/jsonexamples/singlemoleculesystem.json").absolute().as_posix()
    @unittest.skip("testfile not created.")
    def test_write_system_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")

    def test_create_system_information(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_dict = {'gmx_call': ['gmx'],
                         'ion_conc': 150.0,
                         'sim_type': 'singlemol',
                         'temperature': 300.0}
        actual_dict = jsoninputconverter.create_system_information()
        self.assertDictEqual(expected_dict, actual_dict)
    @unittest.skip("testfile not created.")
    def test_create_singlemolecule_system_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")
    @unittest.skip("testfile not created.")
    def test_create_multimolecule_system_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")

    def test_read_molecule_textfile(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_dict = {'mol_name': 'Nup49start',
                         'mol_type': 'protein',
                         'sequence': ['MET',
                                      'PHE',
                                      'GLY',
                                      'LEU',
                                      'ASN',
                                      'LYS',
                                      'ALA',
                                      'SER',
                                      'SER',
                                      'THR']}
        actual_dict  = jsoninputconverter.read_molecule_textfile(self.example_protein_file)
        self.assertDictEqual(expected_dict, actual_dict)