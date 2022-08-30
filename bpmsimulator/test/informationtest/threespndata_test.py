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
import bpmsimulator.information.threespndata as threespndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class ThreeSPNDataTestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/threespn/threespnforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_file = (
            (parent_directory / "resources/threespn/threespnnonbonded.xvg")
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
        actual_contents = threespndata.create_nb_forcefieldtable()
        with open(self.example_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_get_nonbonded_potential_filename(self):
        """Test expected filename is returned.

        Returns
        -------
        None.

        """
        actual_filename = threespndata.get_nonbonded_potential_filename(
            self.actual_filename, 150, 300, 0.6
        )
        self.assertEqual(actual_filename, self.actual_filename)
        with open(self.actual_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_get_bonded_potential_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(8, len(threespndata.get_bonded_potential_filenames()))

    def test_get_bond_potential_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(6, len(list(threespndata.get_bond_potential_filenames())))

    def test_get_dihedral_potential_filenames(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(2, len(list(threespndata.get_dihedral_potential_filenames())))
