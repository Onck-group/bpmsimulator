# -*- coding: utf-8 -*-
"""
Script containing Onebps polysaccharide generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import networkx as nx

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class PolysaccharideGeneratorTestCase(unittest.TestCase):
    """PolysaccharideGenerator Test Case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]



    def test_generate_saccharide_from_json_block(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.fail("not implemented")
    def test_generate_polysacch_from_length_and_type(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.fail("not implemented")
    def test_generate_polysacch_from_monosacch_names(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.fail("not implemented")
    def test_create_monomers(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        self.fail("not implemented")