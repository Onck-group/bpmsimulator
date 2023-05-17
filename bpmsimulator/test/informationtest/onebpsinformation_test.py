# -*- coding: utf-8 -*-
"""
Script for 1BPA data tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
from unittest.mock import patch, mock_open
from bpmsimulator.information import onebps_data

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBPSTestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        
    def test_create_nb_forcefieldtable(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.fail("")

    def test_get_bonded_table_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.fail("")

    def test_get_nonbonded_potential_filename(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.fail("")

    def test_get_angle_potential_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(7, len(onebps_data.get_angle_potential_filenames()))

    def test_get_dihedral_potential_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(9, len(onebps_data.get_dihedral_potential_filenames()))