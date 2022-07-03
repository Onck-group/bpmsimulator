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
import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc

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

        self.example_r_coords = np.array([0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0])
        self.example_k = coulombcalc.kappa_calc()

    def test_coulomb_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                0.000000e00,
                2.034359e01,
                3.834684e00,
                1.018609e00,
                4.022244e-01,
                1.084549e-01,
                4.003580e-02,
                1.534777e-03,
            ]
        )
        actual_values = coulombcalc.coulomb_energy_array(
            150, 300, self.example_r_coords
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_coulomb_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                -10171.794936,
                8254.453098,
                1408.037357,
                308.192269,
                146.884783,
                34.209532,
                19.250509,
                19.250509,
            ]
        )
        actual_values = coulombcalc.coulomb_force_array(150, 300, self.example_r_coords)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_coulombic_debye_huckel_sigmoidal_potential(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                0.000000e00,
                2.034359e01,
                3.834684e00,
                1.018609e00,
                4.022244e-01,
                1.084549e-01,
                4.003580e-02,
                1.534777e-03,
            ]
        )
        actual_values = [
            coulombcalc.coulombic_debye_huckel_sigmoidal_potential(r, self.example_k)
            for r in self.example_r_coords
        ]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_coulombic_debye_huckel_potential(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                0.000000e00,
                2.275023e00,
                1.058136e00,
                5.131049e-01,
                2.799131e-01,
                9.872872e-02,
                3.917567e-02,
                1.534733e-03,
            ]
        )
        actual_values = [
            coulombcalc.coulombic_debye_huckel_potential(r, self.example_k)
            for r in self.example_r_coords
        ]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_coulombic_numerical_potential_force(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                -1137.511266,
                608.443144,
                272.515692,
                116.595892,
                90.592177,
                29.776529,
                18.820466,
                18.820466,
            ]
        )
        input_potentials = [
            coulombcalc.coulombic_debye_huckel_potential(r, self.example_k)
            for r in self.example_r_coords
        ]
        actual_values = coulombcalc.coulombic_numerical_potential_force(
            input_potentials
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
