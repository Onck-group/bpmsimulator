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
    def test_get_table_filenames(self):
        """Test expected number of files are detected.

        Returns
        -------
        None.

        """
        self.assertEqual(18, len(onebpadata.get_table_filenames()))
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
        