# -*- coding: utf-8 -*-
"""
Script containing ThreeSPNbondedTableGenerator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import numpy as np
import bpmsimulator.tablegenerators.threespnnonbondedtablegenerators as threespngen

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreespnNonbondedTableGeneratorTestCase(unittest.TestCase):
    """threespnnonbondedtablegenerator test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.example_r_coords = np.array([0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0])
        self.example_k = threespngen.ioncalc()
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_file = (
            (parent_directory / "resources/threespn/threespnnonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_filename = "nonbondedtable.xvg"

    def tearDown(self):
        """

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)

    def test_create_non_bonded_potential_file(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        threespngen.create_non_bonded_potential_file(
            self.actual_filename, 150, 300, 0.6
        )
        with open(self.actual_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_potentials(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        actual_contents = threespngen.generate_potentials(150, 300, 0.6)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_r_coords(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(3001, len(threespngen.r_coords()))

    def test_coulomb_energy_array(self):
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
        actual_values = threespngen.coulomb_energy_array(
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
        actual_values = threespngen.coulomb_force_array(150, 300, self.example_r_coords)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion6_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = threespngen.dispersion6_energy_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion6_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = threespngen.dispersion6_force_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion12_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = threespngen.dispersion12_energy_array(
            self.example_r_coords, 0.6
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion12_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = threespngen.dispersion12_force_array(self.example_r_coords, 0.6)

    def test_ioncalc(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        self.assertAlmostEqual(1.2732761593863513, self.example_k)

    def test_f(self):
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
            threespngen.f(r, self.example_k) for r in self.example_r_coords
        ]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_df(self):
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
        actual_values = threespngen.df(
            [threespngen.f(r, self.example_k) for r in self.example_r_coords]
        )
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_g_3spn(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = [threespngen.g_3spn(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dg_3spn(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = [threespngen.dg_3spn(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_h_3spn(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = [threespngen.h_3spn(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dh_3spn(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = [threespngen.dh_3spn(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
