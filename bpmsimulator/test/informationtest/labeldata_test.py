# -*- coding: utf-8 -*-
"""
Script for Label data tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
from unittest.mock import patch, mock_open
from bpmsimulator.information import labeldata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class LabelDataTestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/label/labelforcefield.itp")
            .absolute()
            .as_posix()
        )
    def test_create_nb_forcefieldtable(self):
        """Test expected file contents are produced.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        actual_contents = labeldata.create_nb_forcefieldtable(
            electrostatic_pairs=True,
            electrostatic_interactions=labeldata.LABEL_ELECTROSTATIC_EPSILON_DICT
        )
        with open(self.example_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)
        