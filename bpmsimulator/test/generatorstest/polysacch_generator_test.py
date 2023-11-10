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
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonomer
from bpmsimulator.classes.molecule.domain.onebpsdomain import OnebpsDomain
from bpmsimulator.classes.molecule.onebpsmultidomainpolysaccharide import (
    OnebpsMultiDomainPolySaccharide,
    DEFAULT_POTENTIALS_FOR_GROM_1BPS
)
from bpmsimulator.generators import polysacch_generator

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

        self.name="HA"
        self.saccharide_list = ["G", "N", "G", "N", "G"]
        self.potentials = DEFAULT_POTENTIALS_FOR_GROM_1BPS
        self.expected_pdb_contents = """ATOM      1  SG  GCU A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2 SVG  GCU A   1      -0.196   1.236   2.250  1.00  0.00
ATOM      3  SN  NAG A   2      -0.764   2.351   4.500  1.00  0.00
ATOM      4 SVN  NAG A   2      -1.649   3.236   6.750  1.00  0.00
ATOM      5  SG  GCU A   3      -2.764   3.804   9.000  1.00  0.00
ATOM      6 SVG  GCU A   3      -4.000   4.000  11.250  1.00  0.00
ATOM      7  SN  NAG A   4      -5.236   3.804  13.500  1.00  0.00
ATOM      8 SVN  NAG A   4      -6.351   3.236  15.750  1.00  0.00
ATOM      9  SG  GCU A   5      -7.236   2.351  18.000  1.00  0.00
CONECT    1    3
CONECT    3    5
CONECT    5    7
CONECT    7    9
TER
"""
        self.expected_itp = (parent_directory / "resources/onebps/expectedHA.itp").absolute().as_posix()
        self.input_molecule_json = {
            "mol_name": "HA",
            "mol_type": "polysaccharide",
            "sequence": self.saccharide_list
        }

    def test_generate_saccharide_from_json_block(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_saccharide = polysacch_generator.generate_saccharide_from_json_block(self.input_molecule_json, self.potentials)
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_saccharide.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_saccharide.to_itp(actual_saccharide.name)
            )
            
    @unittest.skip("Deprecated: method to be removed once development complete.")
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
        actual_saccharide = polysacch_generator.generate_polysacch_from_monosacch_names(
            self.name,
            self.saccharide_list,
            self.potentials,

        )
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_saccharide.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_saccharide.to_itp(actual_saccharide.name)
            )
        
    def test_create_monomers(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        expected_monomers = {
            0: OnebpsMonomer.from_position_array("G", [[0.0, 0.0, 0.0],
                                                       [0.0, 0.0, 1.0]], 0, "A", bead_start_index=0),
            1: OnebpsMonomer.from_position_array("N", [[3.800, 0.0, 0.0],
                                                       [3.800, 0.0, 1.0]], 1, "A", bead_start_index=2),
            2: OnebpsMonomer.from_position_array("G", [[5.700, 3.291, 0.0],
                                                       [5.700, 3.291, 1.0]], 2, "A",bead_start_index=4),
            3: OnebpsMonomer.from_position_array("N", [[3.800, 6.582, 0.0],
                                                       [3.800, 6.582, 1.0]], 3, "A",bead_start_index=6),
            4: OnebpsMonomer.from_position_array("G", [[0.0, 6.582, 0.0]], 4, "A",bead_start_index=8),
        }
        input_positions = [[0.0, 0.0, 0.0],
                           [0.0, 0.0, 1.0],
                          [3.800, 0.0, 0.0],
                          [3.800, 0.0, 1.0],
                          [5.700, 3.291, 0.0],
[5.700, 3.291, 1.0],
[3.800, 6.582, 0.0],
                                           [3.800, 6.582, 1.0],
                                           [0.0, 6.582, 0.0]
        ]
        
        actual_monomers = polysacch_generator.create_monomers(self.saccharide_list, input_positions,)
        self.assertDictEqual(expected_monomers, actual_monomers)
