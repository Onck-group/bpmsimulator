# -*- coding: utf-8 -*-
"""
Script containing ThreeSPNNucleicAcid generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import numpy as np
import bpmsimulator.generators.threespnnucleicacidgenerator as threespngen
from bpmsimulator.generators.coordinategenerator import generate_nucleic_acid_bead_chain
from bpmsimulator.classes.molecule.threespnnucleicacid import ThreeSPNNucleicAcid
from bpmsimulator.classes.monomer.threespnmonomer import ThreespnMonomer
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.potential.threespn.threespnbondedpotential import ThreeSPNBondedPotential
from bpmsimulator.classes.potential.threespn.threespnanglepotential import ThreeSPNAngulePotential
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import ThreeSPNDihedralPotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreeSPNNucleicAcidGeneratorTestCase(unittest.TestCase):
    """ThreeSPNNucleicAcidGenerator test case."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (parent_directory / "resources/polyA10.txt").absolute().as_posix()
        self.expected_pdb = (parent_directory / "resources/polyA10.pdb").absolute().as_posix()
        self.expected_itp = (parent_directory / "resources/polyA10.itp").absolute().as_posix()
        self.base_list = ["A"]*10
        self.coord_arrays = [np.array([[0.0,0.0,2*7.8],
                                  [0.0,0.0, 3.9+2*7.8],
                                  [4.5,0.0,2*7.8]]),
                           np.array([[0.0,0.0,1*7.8],
                                  [0.0,0.0, 3.9+1*7.8],
                                  [4.5,0.0,1*7.8]]),
                           np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]]),
                           ]
        
        self.monomers = {0:ThreespnMonomer.from_position_array("A", self.coord_arrays[0], 0),
                         1:ThreespnMonomer.from_position_array("A", self.coord_arrays[1], 1, bead_start_index=3),
                         2:ThreespnMonomer.from_position_array("A", self.coord_arrays[2], 2, bead_start_index=6)}
        self.potentials = {"BONDING":ThreeSPNBondedPotential(),
                           "ANGULAR":ThreeSPNAngulePotential(),
                           "DIHEDRAL":ThreeSPNDihedralPotential()
                           }
    def test_generate_nucleic_acid_from_file(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_molecule = threespngen.generate_nucleic_acid_from_file(self.example_file, self.potentials)
        with open(self.expected_pdb, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.read()
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_molecule.to_itp(actual_molecule.name))
    def test_generate_nucleic_acid_from_base_list(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_molecule = threespngen.generate_nucleic_acid_from_base_list("polyA10", self.base_list, self.potentials, generate_nucleic_acid_bead_chain)
        with open(self.expected_pdb, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.read()
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_molecule.to_itp(actual_molecule.name))
    def test_create_monomers(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_monomers = threespngen.create_monomers(["A", "A","A"], self.coord_arrays)
        self.assertEqual(self.monomers, actual_monomers)