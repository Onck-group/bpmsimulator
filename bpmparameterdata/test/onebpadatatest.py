# -*- coding: utf-8 -*-
"""
Script for 1BPA data tests.

@author: mark
"""

import logging
import sys
import pathlib
import unittest
import bpmparameterdata.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class OneBPATestCase(unittest.TestCase):
    """Test Case to check information consistency."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[0]
        self.example_file = (parent_directory / "resources/onebpaforcefield.itp").absolute().as_posix()
    
    def test_create_nb_forcefieldtable(self):
        """Test expected file contents are produced.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        actual_contents = onebpadata.create_nb_forcefieldtable()
        with open(self.example_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_get_mdp_filenames(self):
        """Get expected number of mdp files.

        Returns
        -------
        None.

        """
        self.assertEqual(3, len(onebpadata.get_mdp_filenames()))
    def test_get_bonded_table_filenames(self):
        """Test expected number of files are detected.

        Returns
        -------
        None.

        """
        self.assertEqual(18, len(onebpadata.get_bonded_table_filenames()))
    def test_angle_potential_filenames(self):
        """Test expected number of files detected.

        Returns
        -------
        None.

        """
        self.assertEqual(8, len(list(onebpadata.get_angle_potential_filenames())))
    def test_dihedral_potential_filenames(self):
        """Test expected number of files detected.

        Returns
        -------
        None.

        """
        self.assertEqual(10, len(list(onebpadata.get_dihedral_potential_filenames())))    
        