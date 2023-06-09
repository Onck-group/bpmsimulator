# -*- coding: utf-8 -*-
"""
Script containing 3SPN nucleic acid assembler test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import bpmsimulator.singlemolecule.nucleicacidassembler as nucleicacidassembler

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)


class ThreeSPNNucleicAcidAssemblerTestCase(unittest.TestCase):
    """ThreeSPNNucleicAcidAssembler test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        
    def test_get_coordgen_method(self):
        """Test expected method is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(
            "generate_nucleic_acid_bead_chain",
            nucleicacidassembler.get_coordgen_method(coordgen="ladder").__name__,
        )
        self.assertEqual(
            "generate_nucleic_acid_bead_helix",
            nucleicacidassembler.get_coordgen_method().__name__,
        )
