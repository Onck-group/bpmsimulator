# -*- coding: utf-8 -*-
"""
Script containing OnebpaProtein class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import networkx as nx
import numpy as np
from biomoleculemaker.classes.monomer.onebpamonomer import OnebpaMonomer
from biomoleculemaker.classes.bond.bondmap import BondMap
from biomoleculemaker.classes.polymer.onebpaprotein import OnebpaProtein
from biomoleculemaker.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from biomoleculemaker.classes.potential.onebpaanglepotential import OnebpaAnglePotential
from biomoleculemaker.classes.potential.onebpadihedralpotential import OnebpaDihedralPotential
import bpmparameterdata.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaProteinTestCase(unittest.TestCase):
    """Test case for OnebpaProtein class."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.monomers = {
                         1:OnebpaMonomer("MET", [0.0,0.0,0.0], 1, 1),
                         2:OnebpaMonomer("PHE", [3.800,0.0,0.0], 2, 2),
                         3:OnebpaMonomer("GLY", [5.700, 3.291,0.0], 3, 3),
                         4:OnebpaMonomer("LEU", [3.800, 6.582,0.0], 4, 4),
                         5:OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 5, 5),
            }
        self.bondmap = BondMap({1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {}})
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential()}
        self.protein = OnebpaProtein("Nup49", monomers=self.monomers, bondmap=self.bondmap)
    def test_monomers(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.protein.monomers)
    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.bondmap.bondmap.adj, self.protein.bondmap.bondmap.adj)
    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.protein.potentials.items():
            self.assertDictEqual(self.potentials[pot_type].serialize(), potential.serialize())
    def test_bonding_pairs(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2], [2, 3], [3, 4], [4, 5]]
        self.assertListEqual(expected_list, self.protein.bonding_pairs)
    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[1,2,3],[2,3,4],[3,4,5]]
        self.assertListEqual(expected_list, self.protein.angular_trios)
    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[1,2,3,4], [2,3,4,5]]
        self.assertListEqual(expected_list, self.protein.dihedral_quartets)
    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """TITLE     CHAIN
MODEL        1
ATOM      1  M   MET     1       0.000   0.000   0.000  1.00  0.00
ATOM      2  F   PHE     2       3.800   0.000   0.000  1.00  0.00
ATOM      3  G   GLY     3       5.700   3.291   0.000  1.00  0.00
ATOM      4  L   LEU     4       3.800   6.582   0.000  1.00  0.00
ATOM      5  N   ASN     5       0.000   6.582   0.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5
TER
ENDMDL
"""
        self.assertEqual(expected_pdb, self.protein.to_pdb())
    def test_beads_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """ATOM      1  M   MET     1       0.000   0.000   0.000  1.00  0.00
ATOM      2  F   PHE     2       3.800   0.000   0.000  1.00  0.00
ATOM      3  G   GLY     3       5.700   3.291   0.000  1.00  0.00
ATOM      4  L   LEU     4       3.800   6.582   0.000  1.00  0.00
ATOM      5  N   ASN     5       0.000   6.582   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.protein.beads_to_pdb())
    def test_bonds_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5"""
        self.assertMultiLineEqual(expected_bonds, self.protein.bonds_to_pdb())
    def test_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff =None
        expected_itp = """[ moleculetype ]
; Name      nrexcl
Nup49	    3

[ atoms ]
; nr type resnr residue atom cgnr
1 	 M 	 1 	 MET 	 M 	 1
2 	 F 	 2 	 PHE 	 F 	 2
3 	 G 	 3 	 GLY 	 G 	 3
4 	 L 	 4 	 LEU 	 L 	 4
5 	 N 	 5 	 ASN 	 N 	 5

[ bonds ]
; i  j funct   c0       c1
1 	 2 	 1 	 0.380 	 8038.000
2 	 3 	 1 	 0.380 	 8038.000
3 	 4 	 1 	 0.380 	 8038.000
4 	 5 	 1 	 0.380 	 8038.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 8 	 3 	 1
2 	 3 	 4 	 8 	 1 	 1
3 	 4 	 5 	 8 	 3 	 1

[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
1 	 2 	 3 	 4 	 8 	 31 	 1
2 	 3 	 4 	 5 	 8 	 13 	 1

"""
        self.assertMultiLineEqual(expected_itp, self.protein.to_itp("Nup49"))
    def test_monomers_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_monomers = """1 	 M 	 1 	 MET 	 M 	 1
2 	 F 	 2 	 PHE 	 F 	 2
3 	 G 	 3 	 GLY 	 G 	 3
4 	 L 	 4 	 LEU 	 L 	 4
5 	 N 	 5 	 ASN 	 N 	 5"""
        self.assertMultiLineEqual(expected_monomers, self.protein.monomers_to_itp())
    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds ="""1 	 2 	 1 	 0.380 	 8038.000
2 	 3 	 1 	 0.380 	 8038.000
3 	 4 	 1 	 0.380 	 8038.000
4 	 5 	 1 	 0.380 	 8038.000"""
        self.assertMultiLineEqual(expected_bonds, self.protein.bonds_to_itp())
    def test_angles_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_angles = """1 	 2 	 3 	 8 	 3 	 1
2 	 3 	 4 	 8 	 1 	 1
3 	 4 	 5 	 8 	 3 	 1"""
        self.assertMultiLineEqual(expected_angles, self.protein.angles_to_itp())
    def test_dihedrals_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_dihedrals = """1 	 2 	 3 	 4 	 8 	 31 	 1
2 	 3 	 4 	 5 	 8 	 13 	 1"""
        self.assertMultiLineEqual(expected_dihedrals, self.protein.dihedrals_to_itp())
    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_string = """[SYSTEM]
1
2
3
4
5
"""
        actual_string = self.protein.to_ndx()
        self.assertMultiLineEqual(expected_string, actual_string)
    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_dict = {'bonds': {1: [2], 2: [3], 3: [4], 4: [5], 5: []},
 'monomers': {1: {'beads': {1: {'charge': 0,
                                'id': 1,
                                'mass': 124,
                                'name': 'MET',
                                'position': np.array([0., 0., 0.]),
                                'diameter': 0.6}},
                  'chain_position': 1,
                  'internal_bonds': None,
                  'monomer ID': 1,
                  'residue': 'MET'},
              2: {'beads': {2: {'charge': 0,
                                'id': 2,
                                'mass': 124,
                                'name': 'PHE',
                                'position': np.array([3.8, 0. , 0. ]),
                                'diameter': 0.6}},
                  'chain_position': 2,
                  'internal_bonds': None,
                  'monomer ID': 2,
                  'residue': 'PHE'},
              3: {'beads': {3: {'charge': 0,
                                'id': 3,
                                'mass': 124,
                                'name': 'GLY',
                                'position': np.array([5.7  , 3.291, 0.   ]),
                                'diameter': 0.6}},
                  'chain_position': 3,
                  'internal_bonds': None,
                  'monomer ID': 3,
                  'residue': 'GLY'},
              4: {'beads': {4: {'charge': 0,
                                'id': 4,
                                'mass': 124,
                                'name': 'LEU',
                                'position': np.array([3.8  , 6.582, 0.   ]),
                                'diameter': 0.6}},
                  'chain_position': 4,
                  'internal_bonds': None,
                  'monomer ID': 4,
                  'residue': 'LEU'},
              5: {'beads': {5: {'charge': 0,
                                'id': 5,
                                'mass': 124,
                                'name': 'ASN',
                                'position': np.array([0.   , 6.582, 0.   ]),
                                'diameter': 0.6}},
                  'chain_position': 5,
                  'internal_bonds': None,
                  'monomer ID': 5,
                  'residue': 'ASN'}},
 'potentials': {'ANGULAR': {'constants': {},
                            'functional_form': 'tabulated',
                            'parameters': ['theta'],
                            'potential_type': ('ANGULAR',
                                               'OnebpaAnglePotential')},
                'BONDING': {'constants': {'b0': 0.38, 'kb': 8038},
                            'functional_form': 'kb(r-b0)^2',
                            'parameters': ['r'],
                            'potential_type': ('BONDED',
                                               'UniformHarmonicBondPotential')},
                'DIHEDRAL': {'constants': {},
                             'functional_form': 'tabulated',
                             'parameters': ['phi'],
                             'potential_type': ('DIHEDRAL',
                                                'OnebpaDihedralPotential')}}}
        expected_str = "{'name': 'Nup49', 'potentials': {'BONDING': {'constants': {'kb': 8038, 'b0': 0.38}, 'parameters': ['r'], 'potential_type': ('BONDED', 'UniformHarmonicBondPotential'), 'functional_form': 'kb(r-b0)^2'}, 'ANGULAR': {'constants': {}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'OnebpaAnglePotential'), 'functional_form': 'tabulated'}, 'DIHEDRAL': {'constants': {}, 'parameters': ['phi'], 'potential_type': ('DIHEDRAL', 'OnebpaDihedralPotential'), 'functional_form': 'tabulated'}}, 'monomers': {1: {'beads': {1: {'name': 'MET', 'position': array([0., 0., 0.]), 'mass': 124, 'charge': 0, 'id': 1, 'diameter': 0.6}}, 'monomer ID': 1, 'residue': 'MET', 'chain_position': 1, 'internal_bonds': None}, 2: {'beads': {2: {'name': 'PHE', 'position': array([3.8, 0. , 0. ]), 'mass': 124, 'charge': 0, 'id': 2, 'diameter': 0.6}}, 'monomer ID': 2, 'residue': 'PHE', 'chain_position': 2, 'internal_bonds': None}, 3: {'beads': {3: {'name': 'GLY', 'position': array([5.7  , 3.291, 0.   ]), 'mass': 124, 'charge': 0, 'id': 3, 'diameter': 0.6}}, 'monomer ID': 3, 'residue': 'GLY', 'chain_position': 3, 'internal_bonds': None}, 4: {'beads': {4: {'name': 'LEU', 'position': array([3.8  , 6.582, 0.   ]), 'mass': 124, 'charge': 0, 'id': 4, 'diameter': 0.6}}, 'monomer ID': 4, 'residue': 'LEU', 'chain_position': 4, 'internal_bonds': None}, 5: {'beads': {5: {'name': 'ASN', 'position': array([0.   , 6.582, 0.   ]), 'mass': 124, 'charge': 0, 'id': 5, 'diameter': 0.6}}, 'monomer ID': 5, 'residue': 'ASN', 'chain_position': 5, 'internal_bonds': None}}, 'bonds': {1: [2], 2: [3], 3: [4], 4: [5], 5: []}}"
        actual_dict = self.protein.serialize()
        self.assertMultiLineEqual(expected_str, str(actual_dict))
