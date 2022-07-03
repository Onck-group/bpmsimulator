# -*- coding: utf-8 -*-
"""
Script containing test case for reading json input files.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import sys
import pathlib
import unittest
import bpmsimulator.io.jsoninputreader as jsoninputreader

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class JSONInputReaderTestCase(unittest.TestCase):
    """Test case for jsoninputreader module methods."""

    def setUp(self):
        """Set up before test.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]

    @unittest.skip("testfile not created.")
    def test_read_and_validate_input(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")

    @unittest.skip("testfile not created.")
    def test_validate_against_schema(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")

    @unittest.skip("testfile not created.")
    def test_read_json_file(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")
