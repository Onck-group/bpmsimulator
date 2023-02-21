# -*- coding: utf-8 -*-
"""
Script containing threebpnnonbondedpotential test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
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

    @patch(
        "bpmsimulator.tablegenerators.threebpnnonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_create_non_bonded_potential_file(self, openmock):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        threebpnpot.create_non_bonded_potential_file(
            self.actual_filename, 150, 300, 0.6, sigmoidal=True, onebpa=True
        )
        openmock.assert_any_call(self.actual_filename, "w")
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()

    @patch(
        "bpmsimulator.tablegenerators.threebpnnonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_create_non_bonded_potential_file_legacy(self, openmock):
        """Test expected output is produced. For legacy (Best implementation).

        Returns
        -------
        None.

        """
        threebpnpot.create_non_bonded_potential_file(
            self.actual_filename, 150, 300, 0.6
        )
        openmock.assert_any_call(self.actual_filename, "w")
        with open(self.expected_legacy_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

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
