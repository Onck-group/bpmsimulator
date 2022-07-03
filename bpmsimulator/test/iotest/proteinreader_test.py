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
import bpmsimulator.io.proteinreader as proteinreader

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ProteinReaderTestCase(unittest.TestCase):
    """Test case for proteinreader module methods."""

    def setUp(self):
        """Set up before test.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/onebpa/Nup49.txt").absolute().as_posix()
        )

    def test_read_residue_list_file(self):
        """Test expected information is extracted.

        Test a couple of individual residues, not the complete list, using the
        structure from https://www.uniprot.org/blast/ with chain ID: PRO_0000204867

        Returns
        -------
        None.

        """
        actual_name, actual_reslist = proteinreader.read_residue_list_file(
            self.example_file
        )
        self.assertEqual("Nup49", actual_name)
        self.assertEqual(472, len(actual_reslist))
        self.assertEqual("LEU", actual_reslist[469])
        self.assertEqual("MET", actual_reslist[0])
        self.assertEqual("SER", actual_reslist[230])
