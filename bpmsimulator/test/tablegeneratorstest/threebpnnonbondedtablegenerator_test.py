# -*- coding: utf-8 -*-
"""
Script containing threebpnnonbondedpotential test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import numpy as np
import bpmsimulator.tablegenerators.threebpnnonbondedpotential as threebpnpot

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreebpnNonbondedPotentialTestCase(unittest.TestCase):
    """threebpnnonbondedpotential test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """

        self.example_r_coords = np.array([0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0])
        self.example_k = threebpnpot.coulombcalc.kappa_calc()
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_legacy_file = (
            (parent_directory / "resources/threebpn/threebpnnonbondedlegacy.xvg")
            .absolute()
            .as_posix()
        )
        self.expected_file = (
            (parent_directory / "resources/threebpn/threebpnnonbonded.xvg")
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
        threebpnpot.create_non_bonded_potential_file(
            self.actual_filename, 150, 300, 0.6, sigmoidal=True, onebpa=True
        )
        with open(self.actual_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_non_bonded_potential_file_legacy(self):
        """Test expected output is produced. For legacy (Best implementation).

        Returns
        -------
        None.

        """
        threebpnpot.create_non_bonded_potential_file(
            self.actual_filename, 150, 300, 0.6
        )
        with open(self.actual_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_legacy_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_potentials(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        actual_contents = threebpnpot.generate_potentials(150, 300, 0.6)
        with open(self.expected_legacy_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_dispersion6_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = threebpnpot.dispersion6_energy_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion6_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = threebpnpot.dispersion6_force_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dispersion12_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        actual_values = threebpnpot.dispersion12_energy_array(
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
        actual_values = threebpnpot.dispersion12_force_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
