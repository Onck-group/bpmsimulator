# -*- coding: utf-8 -*-
"""
Script for 3SPN data tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
import bpmsimulator.information.threespndata as threespndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class ThreeSPNDataTestCase(unittest.TestCase):
    """Test Case to check information consistency."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
    def test_get_bonded_potential_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(8, len(threespndata.get_bonded_potential_filenames()))
    def test_get_bond_potential_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(6, len(list(threespndata.get_bond_potential_filenames())))
    def test_get_dihedral_potential_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(2, len(list(threespndata.get_dihedral_potential_filenames())))