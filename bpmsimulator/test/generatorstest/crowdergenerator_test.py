# -*- coding: utf-8 -*-
"""
Script containing OnebpaProtein generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import networkx as nx
from bpmsimulator.generators import crowdergenerator

from bpmsimulator.classes.monomer.crowdermonomer import CrowderMonomer
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.molecule.crowder import Crowder, DEFAULT_POTENTIALS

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
        self.name = "PEG5"
        self.monomer_list = ["PEG"]*5
        self.potentials = DEFAULT_POTENTIALS
        self.expected_pdb_contents = """ATOM      1 PEG  PEG A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2 PEG  PEG A   2       5.196   3.000   0.000  1.00  0.00
ATOM      3 PEG  PEG A   3      10.392   0.000   0.000  1.00  0.00
ATOM      4 PEG  PEG A   4      15.588   3.000   0.000  1.00  0.00
ATOM      5 PEG  PEG A   5      15.588   0.000   5.196  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5
TER
"""
        self.expected_itp_contents = """[ moleculetype ]
; Name      nrexcl
PEG5	    3

[ atoms ]
; nr type resnr residue atom cgnr
1 	 PEG 	 1 	 PEG 	 PEG 	 1
2 	 PEG 	 2 	 PEG 	 PEG 	 2
3 	 PEG 	 3 	 PEG 	 PEG 	 3
4 	 PEG 	 4 	 PEG 	 PEG 	 4
5 	 PEG 	 5 	 PEG 	 PEG 	 5

[ bonds ]
; i  j funct   c0       c1
1 	 2 	 1 	 0.600 	 10000.000
2 	 3 	 1 	 0.600 	 10000.000
3 	 4 	 1 	 0.600 	 10000.000
4 	 5 	 1 	 0.600 	 10000.000

"""
        self.input_molecule_json = {
            "mol_name": self.name,
            "mol_type": "crowder",
            "sequence": self.monomer_list,
        }

    
    def test_generate_crowder_from_json_block(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_crowder = crowdergenerator.generate_crowder_from_json_block(self.input_molecule_json, self.potentials,)
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_crowder.to_pdb())
        self.assertMultiLineEqual(
                self.expected_itp_contents, actual_crowder.to_itp(actual_crowder.name)
        )
        
    def test_generate_crowder_from_monomer_list(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_crowder = crowdergenerator.generate_crowder_from_monomer_list(self.name,
                                                                             self.monomer_list, self.potentials
                                                                             )
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_crowder.to_pdb())
        self.assertMultiLineEqual(
                self.expected_itp_contents, actual_crowder.to_itp(actual_crowder.name)
        )
        
    def test_create_monomers(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        
        expected_monomers = { 
            0: CrowderMonomer("PEG", [0.0, 0.0, 0.0], 0, 1),
            1: CrowderMonomer("PEG", [3.800, 0.0, 0.0], 1, 2),
            2: CrowderMonomer("PEG", [5.700, 3.291, 0.0], 2, 3),
            3: CrowderMonomer("PEG", [3.800, 6.582, 0.0], 3, 4),
            4: CrowderMonomer("PEG", [0.0, 6.582, 0.0], 4, 5),
        }
        input_positions = crowdergenerator.coordgen.generate_bead_coil(5)
        input_residues = ["PEG"]*5
        actual_monomers = crowdergenerator.create_monomers(input_residues, input_positions)
        self.assertDictEqual(expected_monomers, actual_monomers)
