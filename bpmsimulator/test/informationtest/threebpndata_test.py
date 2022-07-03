# -*- coding: utf-8 -*-
"""
Script for 3SPN data tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
import bpmsimulator.information.threebpndata as threebpndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class ThreeBPNDataTestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/threebpn/threebpnforcefield.itp")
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
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)

    def test_create_nb_forcefieldtable(self):
        """Test expected file contents are produced.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        actual_contents = threebpndata.create_nb_forcefieldtable(onebpa=True)
        with open(self.example_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_get_nonbonded_potential_filename(self):
        """Test expected filename is returned.

        Returns
        -------
        None.

        """
        actual_filename = threebpndata.get_nonbonded_potential_filename(
            self.actual_filename, 150, 300, 0.6, sigmoidal=True, onebpa=True
        )
        self.assertEqual(actual_filename, self.actual_filename)
        with open(self.actual_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
