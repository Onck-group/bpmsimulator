# -*- coding: utf-8 -*-
"""
CG PDB file reader test case.

:Authors:
    Martijn Feenstra <>
    Mark Driver <mdd31>
"""

import logging
import sys
import pathlib
import os
import unittest
from bpmsimulator.io import cgpdbreader
from bpmsimulator.classes.molecule.domain.foldedonebpacationpidomain import OnebpaCationPiDomain, FoldedOnebpaCationPiDomain
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonomer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class CGPDBReaderTestCase(unittest.TestCase):
    """test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_protein_pdb = (
            (parent_directory / "resources/examplecgprotein.pdb")
            .absolute()
            .as_posix()
        )
        self.example_cg_glycoprotein = (
            (parent_directory / "resources/examplecgglycoprotein.pdb")
            .absolute()
            .as_posix()
        )
        self.cg_universe = cgpdbreader.read_cg_pdb_file(self.example_protein_pdb)
        self.cg_glycoprotein_universe =  cgpdbreader.read_cg_pdb_file(self.example_cg_glycoprotein)
        self.idr_monomers = {
            0: OnebpaMonomer("MET", [0.0, 0.0, 0.0], 0, 1),
            1: OnebpaMonomer("PHE", [3.800, 0.0, 0.0], 1, 2),
            2: OnebpaMonomer("GLY", [7.600, 0.0, 0.0], 2, 3),
            3: OnebpaMonomer("LEU", [11.400, 0.0, 0.0], 3, 4),
            4: OnebpaMonomer("ASN", [15.200, 0.0, 0.0], 4, 5),
        }
        self.folded_monomers = {
            5: OnebpaMonomer("ALA", [6.957, 1.731, 0.626], 5, 6, folded=True),
            6: OnebpaMonomer("THR", [ 5.931, -1.892, -0.279], 6, 7, folded=True),
            7: OnebpaMonomer("GLY", [ 4.569, -1.407, -3.861], 7, 8, folded=True),
            8: OnebpaMonomer("LYS", [ 0.918, -2.504, -3.18 ], 8, 9, folded=True),
            9: OnebpaMonomer("TRP", [-2.632, -1.198, -2.639], 9, 10, folded=True)
        }
        self.saccharide_monomer = OnebpsMonomer.from_position_array("G", [[0.0, 0.0, 0.0],
                                                                          [0.0, 0.0, 1.0]], 5,bead_start_index=5)
    def test_parse_cg_pdb_file(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_domains = cgpdbreader.parse_cg_pdb_file(self.example_protein_pdb, 
                                                       domain_data={"IDR":{"start":1, "end":5,
                                                                           "segid":"A"},
                                                                    "FOLDED":{"start":6, "end":10,
                                                                                        "segid":"A"}})
        self.assertListEqual(["FOLDED", "IDR"], sorted(actual_domains.keys()))
        self.assertDictEqual(self.idr_monomers, actual_domains["IDR"])
        self.assertDictEqual(self.folded_monomers, actual_domains["FOLDED"])
    def test_create_domain_monomers(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_monomers = cgpdbreader.create_domain_monomers(self.cg_universe, 
                                                             domain_end=5)
        self.assertDictEqual(self.idr_monomers, actual_monomers)
    def test_create_monomers(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_monomers = cgpdbreader.create_monomers(self.cg_universe.residues[0:5])
        self.assertDictEqual(self.idr_monomers, actual_monomers)
    def test_create_monomer(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_monomer = cgpdbreader.create_monomer(self.cg_universe.residues[0])
        self.assertEqual(self.idr_monomers[0], actual_monomer)
    def test_create_monomer_saccharide(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_monomer = cgpdbreader.create_monomer(self.cg_glycoprotein_universe.residues[5],domain_type="saccharide")
        self.assertEqual(self.saccharide_monomer, actual_monomer)
    def test_create_residue_selection(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_selection = cgpdbreader.create_residue_selection(domain_end=5)
        self.assertEqual("segid A and resid 1:5", actual_selection)
    def test_read_cg_pdb_file(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_universe = self.cg_universe
        self.assertEqual(10, len(actual_universe.atoms))
        self.assertEqual(10, len(actual_universe.residues))
