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
from bpmsimulator.information import crowderdata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class CrowderDataTestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
    def test_create_nb_forcefieldtable(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        actual_contents = crowderdata.create_nb_forcefieldtable()
        expected_contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
PEG 	 PEG 	 88 	 0.000000 	 A  	 0.000000E+00  	 5.000000E+00

"""
        self.assertMultiLineEqual(expected_contents, actual_contents)