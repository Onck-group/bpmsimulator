# -*- coding: utf-8 -*-
"""
Script containing coulombicpotentialcalculator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import numpy as np
import bpmsimulator.tablegenerators.nonbondedpotentialcalculator as nonbondcalc

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class CoulombicPotentialCalculatorTestCase(unittest.TestCase):
    """onebpanonbondedpotential test case."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        
        self.example_r_coords = np.array([0.2,0.3,0.5,0.75,1.0,1.5,2.0,4.0])
    def test_r_coords(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(3001, len(nonbondcalc.r_coords()))