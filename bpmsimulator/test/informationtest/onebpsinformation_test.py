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
        self.maxDiff = None
        expected_table = """[ atomtypes ]
;name   mass  charge ptype        sigma             epsilon
SG 	 SG 	 175.116 	 0 	 A  	 0.000000E+00  	 0.000000E+00
SN 	 SN 	 203.194 	 0 	 A  	 0.000000E+00  	 0.000000E+00
SA 	 SA 	 282.243 	 0 	 A  	 0.000000E+00  	 0.000000E+00
SS 	 SS 	 282.243 	 0 	 A  	 0.000000E+00  	 0.000000E+00
SVG 	 SVG 	 0.000 	 -1 	 V  	 5.000000E+00  	 5.000000E+00
SVN 	 SVN 	 0.000 	 0 	 V  	 5.000000E+00  	 5.000000E+00
SVA 	 SVA 	 0.000 	 -1 	 V  	 5.000000E+00  	 5.000000E+00
SVS 	 SVS 	 0.000 	 -1 	 V  	 5.000000E+00  	 5.000000E+00
SGU 	 SGU 	 175.116 	 0 	 A  	 0.000000E+00  	 0.000000E+00
SAU 	 SAU 	 282.243 	 0 	 A  	 0.000000E+00  	 0.000000E+00
SSU 	 SSU 	 282.243 	 0 	 A  	 0.000000E+00  	 0.000000E+00
SVGU 	 SVGU 	 0.000 	 0 	 V  	 5.000000E+00  	 5.000000E+00
SVAU 	 SVAU 	 0.000 	 0 	 V  	 5.000000E+00  	 5.000000E+00
SVSU 	 SVSU 	 0.000 	 0 	 V  	 5.000000E+00  	 5.000000E+00

"""
        actual_string = onebps_data.create_nb_forcefieldtable()
        self.assertMultiLineEqual(expected_table, actual_string)

    def test_get_bonded_table_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(16, len(onebps_data.get_bonded_table_filenames()))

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
