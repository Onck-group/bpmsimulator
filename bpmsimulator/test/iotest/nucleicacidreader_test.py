# -*- coding: utf-8 -*-
"""
Script containing test case for reading pdb files.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import sys
import pathlib
import unittest
import bpmsimulator.io.nucleicacidreader as nucleicacidreader

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class NucleicAcidReaderTestCase(unittest.TestCase):
    """Test case for nucleicacidreader module methods."""

    def setUp(self):
        """Set up before test.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/threebpn/polyA10.txt").absolute().as_posix()
        )

    def test_read_base_residue_file(self):
        """Test expected base sequence is read in.

        Returns
        -------
        None.

        """
        expected_name = "polyA10"
        expected_sequence = ["A"] * 10
        actual_name, actual_sequence = nucleicacidreader.read_base_residue_file(
            self.example_file
        )
        self.assertEqual(expected_name, actual_name)
        self.assertListEqual(expected_sequence, actual_sequence)
