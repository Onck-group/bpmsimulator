# -*- coding: utf-8 -*-
"""
Script containing nonbondedpotentialcalculator test case.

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


class NonbondedPotentialCalculatorTestCase(unittest.TestCase):
    """panonbondedpotentialcalculator test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """

        self.example_r_coords = np.array([0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0])

    def test_r_coords(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(3001, len(nonbondcalc.r_coords()))

    def test_g_ali(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                -2.556667e02,
                -8.500000e01,
                -3.647979e00,
                -1.677722e-01,
                -1.679616e-02,
                -6.553600e-04,
                -6.561000e-05,
                -2.562891e-07,
            ]
        )
        actual_values = [nonbondcalc.g_ali(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dg_ali(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                -1.706667e03,
                -1.706667e03,
                -4.777574e01,
                -1.789570e00,
                -1.343693e-01,
                -3.495253e-03,
                -2.624400e-04,
                -5.125781e-07,
            ]
        )
        actual_values = [nonbondcalc.dg_ali(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_h_ali(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                9.386667e02,
                2.560000e02,
                4.299817e00,
                1.677722e-01,
                1.679616e-02,
                6.553600e-04,
                6.561000e-05,
                2.562891e-07,
            ]
        )
        actual_values = [nonbondcalc.h_ali(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dh_ali(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                6.826667e03,
                6.826667e03,
                6.879707e01,
                1.789570e00,
                1.343693e-01,
                3.495253e-03,
                2.624400e-04,
                5.125781e-07,
            ]
        )
        actual_values = [nonbondcalc.dh_ali(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
