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
import bpmsimulator.io.jsoninputreader as jsoninputreader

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
        self.example_protein_file = (parent_directory / "resources/Nup49.txt").absolute().as_posix()
    
    @unittest.skip("testfile not created.")
    def test_write_system_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")
    @unittest.skip("testfile not created.")
    def test_create_system_information(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")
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
    @unittest.skip("testfile not created.")
    def test_read_molecule_textfile(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")