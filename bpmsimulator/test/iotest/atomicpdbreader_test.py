# -*- coding: utf-8 -*-
"""
Atomic PDB file reader test case.

:Authors:
    Martijn Feenstra <>
"""

import logging
import sys
import pathlib
import os
import unittest
import bpmsimulator.io.atomicpdbreader as atomicpdbreader

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class AtomicPDBReaderTestCase(unittest.TestCase):
    """test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_pdb = (
            (parent_directory / "resources/exampleatomicrna.pdb").absolute().as_posix()
        )

    def test_parse_atomic_pdb_file(self):
        """Test expected universe is read in.

        Returns
        -------
        None.

        """
        actual_universe = atomicpdbreader.parse_atomic_pdb_file(self.example_pdb)
        self.assertEqual(413, len(actual_universe.atoms))
        # Think of a couple of other details to check- # residues?/sequence?
        self.assertEqual(13, len(actual_universe.residues))
        self.assertListEqual(
            ["G", "C", "G", "U", "U", "A", "A", "U", "U", "C", "G", "C", "A"],
            actual_universe.residues.resnames.tolist(),
        )
