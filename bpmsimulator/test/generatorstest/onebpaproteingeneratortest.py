# -*- coding: utf-8 -*-
"""
Script containing OnebpaProtein class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import networkx as nx
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
from bpmsimulator.classes.polymer.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpadihedralpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpadispersionpotential import OnebpaDispersionPotential
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class OneBpaProteinGeneratorTestCase(unittest.TestCase):
    """OneBpaProteinGenerator Test Case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (parent_directory / "resources/Nup49_lowcharge.txt").absolute().as_posix()
        self.expected_pdb = (parent_directory / "resources/Nup49_lowcharge.pdb").absolute().as_posix()
        self.expected_itp = (parent_directory / "resources/Nup49_lowcharge.itp").absolute().as_posix()
        self.name, self.residue_list = onebpagen.proteinreader.read_residue_list_file(self.example_file)
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB": OnebpaCoulombPotential(150.0, 300),
                             "DISPERSION":OnebpaDispersionPotential()}
    def test_generate_protein_from_residue_list_file(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_residue_list_file(self.example_file, self.potentials)
        with open(self.expected_pdb, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.read()
            self.assertMultiLineEqual(expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_protein.to_itp(actual_protein.name))
    def test_generate_protein_from_residue_list(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_residue_list(self.name,
                                                                      self.residue_list,
                                                                      self.potentials,
                                                                      position_generator=onebpagen.coordgen.generate_bead_coil)
        with open(self.expected_pdb, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.read()
            self.assertMultiLineEqual(expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_protein.to_itp(actual_protein.name))
    def test_create_monomers(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_monomers = {
                         0:OnebpaMonomer("MET", [0.0,0.0,0.0], 0, 1),
                         1:OnebpaMonomer("PHE", [3.800,0.0,0.0], 1, 2),
                         2:OnebpaMonomer("GLY", [5.700, 3.291,0.0], 2, 3),
                         3:OnebpaMonomer("LEU", [3.800, 6.582,0.0], 3, 4),
                         4:OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 4, 5),
            }
        input_positions = onebpagen.coordgen.generate_bead_coil(5)
        input_residues = ["MET", "PHE", "GLY", "LEU", "ASN"]
        actual_monomers = onebpagen.create_monomers(input_residues, input_positions)
        self.assertDictEqual(expected_monomers, actual_monomers)
    def test_generate_bondmap(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_map = nx.DiGraph({0: {1: {}}, 1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {}})
        actual_map = onebpagen.generate_bondmap(5)
        LOGGER.info(actual_map.bondmap.adj)
        self.assertEqual(expected_map.adj, actual_map.bondmap.adj)
        
        