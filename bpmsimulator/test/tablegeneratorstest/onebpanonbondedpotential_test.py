# -*- coding: utf-8 -*-
"""
Script containing onebpabondedpotential test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import numpy as np
import bpmsimulator.tablegenerators.onebpanonbondedpotential as onebpanonpot

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaNonbondedPotentialTestCase(unittest.TestCase):
    """onebpanonbondedpotential test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """

        self.example_r_coords = np.array([0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0])
        self.example_k = onebpanonpot.coulombcalc.kappa_calc()
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_file = (
            (parent_directory / "resources/onebpa/onebpanonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_filename = "nonbondedtable.xvg"
        self.expected_catpi_file = (
            (parent_directory / "resources/onebpa/onebpacatpinonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_catpi_filename = "nonbondedcatpi.xvg"

    def tearDown(self):
        """

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)
        if os.path.isfile(self.actual_catpi_filename):
            os.remove(self.actual_catpi_filename)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_create_non_bonded_potential_file(self, openmock):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        onebpanonpot.create_non_bonded_potential_file(
            self.actual_filename, 150, 300, 0.6
        )
        openmock.assert_any_call(self.actual_filename, "w")
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_create_catpi_potential_file(self, openmock):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        onebpanonpot.create_catpi_potential_file(
            self.actual_catpi_filename, 150, 300, 0.6
        )
        openmock.assert_any_call(self.actual_catpi_filename, "w")
        with open(self.expected_catpi_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    def test_generate_potentials(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        actual_contents = onebpanonpot.generate_potentials(150, 300, 0.6)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_catpi_potentials(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        actual_contents = onebpanonpot.generate_catpi_potentials(150, 300, 0.6)
        with open(self.expected_catpi_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_dispersion6_energy_array(self):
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
        actual_values = onebpanonpot.dispersion6_energy_array(
            self.example_r_coords, 0.6
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion6_force_array(self):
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
        actual_values = onebpanonpot.dispersion6_force_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion12_energy_array(self):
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
        actual_values = onebpanonpot.dispersion12_energy_array(
            self.example_r_coords, 0.6
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion12_force_array(self):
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
        actual_values = onebpanonpot.dispersion12_force_array(
            self.example_r_coords, 0.6
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_cation_pi_dispersion6_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                -1.366875e02,
                -4.556250e01,
                -2.125764e00,
                -1.866240e-01,
                -3.321506e-02,
                -2.916000e-03,
                -5.189854e-04,
                -8.109146e-06,
            ]
        )
        actual_values = onebpanonpot.cation_pi_dispersion6_energy_array(
            self.example_r_coords, 0.45
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_cation_pi_dispersion6_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                -9.112500e02,
                -9.112500e02,
                -2.550917e01,
                -1.492992e00,
                -1.992904e-01,
                -1.166400e-02,
                -1.556956e-03,
                -1.216372e-05,
            ]
        )
        actual_values = onebpanonpot.cation_pi_dispersion6_force_array(
            self.example_r_coords, 0.45
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_cation_pi_dispersion12_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                2.819180e02,
                7.688672e01,
                1.291402e00,
                5.038848e-02,
                5.044538e-03,
                1.968300e-04,
                1.970523e-05,
                7.697354e-08,
            ]
        )
        actual_values = onebpanonpot.cation_pi_dispersion12_energy_array(
            self.example_r_coords, 0.45
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_cation_pi_dispersion12_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                2.050313e03,
                2.050313e03,
                2.066243e01,
                5.374771e-01,
                4.035630e-02,
                1.049760e-03,
                7.882090e-05,
                1.539471e-07,
            ]
        )
        actual_values = onebpanonpot.cation_pi_dispersion12_force_array(
            self.example_r_coords, 0.45
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_ioncalc(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        self.assertAlmostEqual(1.2732761593863513, self.example_k)

    def test_g_catpi(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                -1.366875e02,
                -4.556250e01,
                -2.125764e00,
                -1.866240e-01,
                -3.321506e-02,
                -2.916000e-03,
                -5.189854e-04,
                -8.109146e-06,
            ]
        )
        actual_values = [onebpanonpot.g_catpi(r, 0.45) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dg_catpi(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                -9.112500e02,
                -9.112500e02,
                -2.550917e01,
                -1.492992e00,
                -1.992904e-01,
                -1.166400e-02,
                -1.556956e-03,
                -1.216372e-05,
            ]
        )
        actual_values = [onebpanonpot.dg_catpi(r, 0.45) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_h_catpi(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                2.819180e02,
                7.688672e01,
                1.291402e00,
                5.038848e-02,
                5.044538e-03,
                1.968300e-04,
                1.970523e-05,
                7.697354e-08,
            ]
        )
        actual_values = [onebpanonpot.h_catpi(r, 0.45) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dh_catpi(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array(
            [
                2.050313e03,
                2.050313e03,
                2.066243e01,
                5.374771e-01,
                4.035630e-02,
                1.049760e-03,
                7.882090e-05,
                1.539471e-07,
            ]
        )
        actual_values = [onebpanonpot.dh_catpi(r, 0.45) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
