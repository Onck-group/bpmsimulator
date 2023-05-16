# -*- coding: utf-8 -*-
"""
Script containing Ligand generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import numpy as np
from bpmsimulator.generators import ligandgenerator
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.threebpnnucleicacid import DEFAULT_POTENTIALS

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class NucleicAcidGeneratorTestCase(unittest.TestCase):
    """NucleicAcidGenerator test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_pdb_nadh = (
            (parent_directory / "resources/ligand/nadh.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp_nadh = (
            (parent_directory / "resources/ligand/nadh.itp")
            .absolute()
            .as_posix()
        )
        
        self.nadh_ligand_json = {"mol_type":"ligand",
                                 "mol_name":"NADH",
                                 "sequence": None}
    
    def test_generate_ligand_from_json_block(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_molecule = ligandgenerator.generate_ligand_from_json_block(self.nadh_ligand_json, DEFAULT_POTENTIALS)
        with open(self.expected_pdb_nadh, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_nadh, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )
    def test_generate_nadh_ligand(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        actual_molecule = ligandgenerator.generate_nadh_ligand(DEFAULT_POTENTIALS)
        with open(self.expected_pdb_nadh, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_nadh, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )