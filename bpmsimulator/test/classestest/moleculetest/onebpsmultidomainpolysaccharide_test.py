# -*- coding: utf-8 -*-
"""
Script containing OnebpsMultiDomainPolysaccharide class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import copy
import networkx as nx
import numpy as np
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.bond.saccharidedomainbondmap import SaccharideDomainBondMap
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonomer
from bpmsimulator.classes.molecule.domain.onebpsdomain import OnebpsDomain
from bpmsimulator.classes.molecule.onebpsmultidomainpolysaccharide import (
    OnebpsMultiDomainPolySaccharide,
    DEFAULT_POTENTIALS_FOR_GROM_1BPS
)

import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OnebpsMultiDomainPolySaccharideTestCase(unittest.TestCase):
    """Test case for Onebpadomain class."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.monomers = {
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
        self.translated_monomers = {
            0: OnebpsMonomer.from_position_array("G", [[0.0, 0.0, 3.0],
                                                       [0.0, 0.0, 4.0]], 0, "A", bead_start_index=0),
            1: OnebpsMonomer.from_position_array("N", [[3.800, 0.0, 3.0],
                                                       [3.800, 0.0, 4.0]], 1, "A", bead_start_index=2),
            2: OnebpsMonomer.from_position_array("G", [[5.700, 3.291, 3.0],
                                                       [5.700, 3.291, 4.0]], 2, "A", bead_start_index=4),
            3: OnebpsMonomer.from_position_array("N", [[3.800, 6.582, 3.0],
                                                       [3.800, 6.582, 4.0]], 3, "A", bead_start_index=6),
            4: OnebpsMonomer.from_position_array("G", [[0.0, 6.582, 3.0]], 4, "A", bead_start_index=8),
        }
        self.rotated_monomers = {
            0: OnebpsMonomer.from_position_array("G", [[0.0, 0.0, 0.0],
                                                       [0.0, 0.0, 1.0]], 0, "A", bead_start_index=0),
            1: OnebpsMonomer.from_position_array("N", [[-3.800, 0.0, 0.0],
                                                       [-3.800, 0.0, 1.0]], 1, "A", bead_start_index=2),
            2: OnebpsMonomer.from_position_array("G", [[-5.700, -3.291, 0.0],
                                                       [-5.700, -3.291, 1.0]], 2, "A", bead_start_index=4),
            3: OnebpsMonomer.from_position_array("N", [[-3.800, -6.582, 0.0],
                                                       [-3.800, -6.582, 1.0]], 3, "A", bead_start_index=6),
            4: OnebpsMonomer.from_position_array("G", [[0.0, -6.582, 0.0]], 4, "A", bead_start_index=8),
        }
        self.beads = {
            # self.monomers[i].beads[0].id: self.monomers[i].beads[0]
            # for i in self.monomers.keys()
        }
        for monomer in self.monomers.values():
            self.beads.update({bead.id: bead for bead in monomer.beads})
        self.domainbondmap = SaccharideDomainBondMap({0: {2: {}}, 2: {4: {}}, 4: {6: {}}, 6: {8: {}}, 8: {}})
        self.bondmap = BondMap(domainmaps={"HA":self.domainbondmap}, domain_connections={})
        self.potentials = DEFAULT_POTENTIALS_FOR_GROM_1BPS
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 0, 1]), 180
        )

        self.saccharide = OnebpsDomain(
            "HA",
            monomers=self.monomers,
            bondmap=self.domainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.translated_saccharide = OnebpsDomain(
            "HA",
            monomers=self.translated_monomers,
            bondmap=self.domainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.rotated_saccharide = OnebpsDomain(
            "HA",
            monomers=self.rotated_monomers,
            bondmap=self.domainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.polysaccharide = OnebpsMultiDomainPolySaccharide(
            "HA",
            domains={self.saccharide.name:self.saccharide},
            bondmap=self.bondmap,
            potentials=self.potentials
        )
        self.translated_polysaccharide = OnebpsMultiDomainPolySaccharide(
            "HA",
            domains={self.translated_saccharide.name:self.translated_saccharide},
            bondmap=self.bondmap,
            potentials=self.potentials
        )
        self.rotated_polysaccharide = OnebpsMultiDomainPolySaccharide(
            "HA",
            domains={self.rotated_saccharide.name:self.rotated_saccharide},
            bondmap=self.bondmap,
            potentials=self.potentials
        )
    
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.potentials
        del self.polysaccharide
        del self.translated_polysaccharide
        del self.rotated_polysaccharide

    def test_has_same_topology(self):
        """Test expected information is compared.

        Returns
        -------
        None.

        """
        self.assertTrue(self.polysaccharide.has_same_topology(self.polysaccharide))
        self.assertTrue(self.polysaccharide.has_same_topology(self.rotated_polysaccharide))
        self.assertTrue(self.polysaccharide.has_same_topology(self.translated_polysaccharide))

    def test_monomers(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.polysaccharide.monomers)

    def test_beads(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.beads, self.polysaccharide.beads)

    def test_bead_index_range(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {"start": 0, "end": 8}
        self.assertDictEqual(expected_dict, self.polysaccharide.bead_index_range)

    def test_residues(self):
        """Test expected infomration is stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.polysaccharide.residues())

    def test_particle_positions(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_positions = {
            0: [0.0, 0.0, 0.0],
            1: [0.0, 0.0, 1.0],
            2: [3.800, 0.0, 0.0],
            3: [3.800, 0.0, 1.0],
            4: [5.700, 3.291, 0.0],
            5: [5.700, 3.291, 1.0],
            6: [3.800, 6.582, 0.0],
            7: [3.800, 6.582, 1.0],
            8: [0.0, 6.582, 0.0],
        }
        actual_positions = self.polysaccharide.particle_positions
        for bead_id, bead_position in actual_positions.items():
            with self.subTest(bead_id=bead_id):
                np.testing.assert_allclose(bead_position, expected_positions[bead_id])

    def test_ordered_particle_positions(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_positions = np.array(
            [
               [0.0, 0.0, 0.0],
               [0.0, 0.0, 1.0],
               [3.800, 0.0, 0.0],
               [3.800, 0.0, 1.0],
               [5.700, 3.291, 0.0],
               [5.700, 3.291, 1.0],
               [3.800, 6.582, 0.0],
               [3.800, 6.582, 1.0],
               [0.0, 6.582, 0.0],
            ]
        )
        np.testing.assert_allclose(
            self.polysaccharide.ordered_particle_positions, expected_positions
        )

    def test_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = {0: 175.116, 1:0.0, 2: 203.194, 3:0.0, 4: 175.116, 5:0.0, 6: 203.194, 7:0.0, 8: 175.116}
        actual_masses = self.polysaccharide.particle_masses
        for bead_id, bead_mass in actual_masses.items():
            with self.subTest(bead_id=bead_id):
                self.assertAlmostEqual(expected_masses[bead_id], bead_mass)

    def test_ordered_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = np.array([175.116, 0.0, 203.194, 0.0, 175.116, 0.0, 203.194, 0.0, 175.116])
        np.testing.assert_allclose(
            self.polysaccharide.ordered_particle_masses, expected_masses
        )

    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.bondmap.bondmap.adj, self.polysaccharide.bondmap.bondmap.adj)

    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.polysaccharide.potentials.items():
            self.assertDictEqual(
                self.potentials[pot_type].serialize(), potential.serialize()
            )

    def test_bonding_pairs(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
            [0, 2],
            [2, 4],
            [4, 6],
            [
                6,
                8,
            ],
        ]
        self.assertListEqual(expected_list, self.polysaccharide.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 2, 4], [2, 4, 6], [4, 6, 8]]
        self.assertListEqual(expected_list, self.polysaccharide.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 2, 4, 6], [2, 4, 6, 8]]
        self.assertListEqual(expected_list, self.polysaccharide.dihedral_quartets)

    def test_centre_of_mass(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.728708, 3.291   , 0.      ])
        actual_position = self.polysaccharide.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.955556, 2.925333, 0.444444 ])
        actual_position = self.polysaccharide.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position, atol=1e-5)

    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 5.7, "y": 6.582, "z": 1.0, "max": 6.582}
        self.assertDictEqual(expected_dict, self.polysaccharide.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 0.0, "y": 0.0, "z": 0.0, "min": 0.0}
        self.assertDictEqual(expected_dict, self.polysaccharide.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([5.7, 6.582, 1.0])
        np.testing.assert_allclose(
            self.polysaccharide.molecule_dimensions, expected_dimensions
        )

    def test_molecule_length(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_length = 26.25
        actual_length = self.polysaccharide.molecule_length
        self.assertAlmostEqual(expected_length, actual_length)

    def test_translate(self):
        """Test expected information polymer was generated.

        Returns
        -------
        None.

        """
        translated_polysaccharide = self.polysaccharide.translate([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_polysaccharide, translated_polysaccharide)

    def test_translate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.polysaccharide.translate_self([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_polysaccharide, self.polysaccharide)

    def test_rotate(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        rotated_polysaccharide = self.polysaccharide.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_polysaccharide, rotated_polysaccharide)

    def test_rotate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.polysaccharide.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_polysaccharide, self.polysaccharide)

    def test_create_copy(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        polysaccharide_copy = self.polysaccharide.create_copy(
            bead_id_start=5,
            monomer_id_start=5,
            chain_id="B",
            potentials=copy.deepcopy(self.potentials),
        )

        expected_pdb = """ATOM      6  SG  GCU B   6       0.000   0.000   0.000  1.00  0.00
ATOM      7 SVG  GCU B   6       0.000   0.000   1.000  1.00  0.00
ATOM      8  SN  NAG B   7       3.800   0.000   0.000  1.00  0.00
ATOM      9 SVN  NAG B   7       3.800   0.000   1.000  1.00  0.00
ATOM     10  SG  GCU B   8       5.700   3.291   0.000  1.00  0.00
ATOM     11 SVG  GCU B   8       5.700   3.291   1.000  1.00  0.00
ATOM     12  SN  NAG B   9       3.800   6.582   0.000  1.00  0.00
ATOM     13 SVN  NAG B   9       3.800   6.582   1.000  1.00  0.00
ATOM     14  SG  GCU B  10       0.000   6.582   0.000  1.00  0.00
CONECT    6    8
CONECT    8   10
CONECT   10   12
CONECT   12   14
TER
"""
        self.assertEqual(expected_pdb, polysaccharide_copy.to_pdb())

    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """ATOM      1  SG  GCU A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2 SVG  GCU A   1       0.000   0.000   1.000  1.00  0.00
ATOM      3  SN  NAG A   2       3.800   0.000   0.000  1.00  0.00
ATOM      4 SVN  NAG A   2       3.800   0.000   1.000  1.00  0.00
ATOM      5  SG  GCU A   3       5.700   3.291   0.000  1.00  0.00
ATOM      6 SVG  GCU A   3       5.700   3.291   1.000  1.00  0.00
ATOM      7  SN  NAG A   4       3.800   6.582   0.000  1.00  0.00
ATOM      8 SVN  NAG A   4       3.800   6.582   1.000  1.00  0.00
ATOM      9  SG  GCU A   5       0.000   6.582   0.000  1.00  0.00
CONECT    1    3
CONECT    3    5
CONECT    5    7
CONECT    7    9
TER
"""
        self.assertEqual(expected_pdb, self.polysaccharide.to_pdb())

    def test_beads_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """ATOM      1  SG  GCU A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2 SVG  GCU A   1       0.000   0.000   1.000  1.00  0.00
ATOM      3  SN  NAG A   2       3.800   0.000   0.000  1.00  0.00
ATOM      4 SVN  NAG A   2       3.800   0.000   1.000  1.00  0.00
ATOM      5  SG  GCU A   3       5.700   3.291   0.000  1.00  0.00
ATOM      6 SVG  GCU A   3       5.700   3.291   1.000  1.00  0.00
ATOM      7  SN  NAG A   4       3.800   6.582   0.000  1.00  0.00
ATOM      8 SVN  NAG A   4       3.800   6.582   1.000  1.00  0.00
ATOM      9  SG  GCU A   5       0.000   6.582   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.polysaccharide.beads_to_pdb())

    def test_bonds_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """CONECT    1    3
CONECT    3    5
CONECT    5    7
CONECT    7    9"""
        self.assertMultiLineEqual(expected_bonds, self.polysaccharide.bonds_to_pdb())

    def test_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_itp = """[ moleculetype ]
; Name      nrexcl
HA	    3

[ atoms ]
; nr type resnr residue atom cgnr
1 	 SG 	 1 	 GCU 	 SG 	 1
2 	 SVG 	 1 	 GCU 	 SVG 	 2
3 	 SN 	 2 	 NAG 	 SN 	 3
4 	 SVN 	 2 	 NAG 	 SVN 	 4
5 	 SG 	 3 	 GCU 	 SG 	 5
6 	 SVG 	 3 	 GCU 	 SVG 	 6
7 	 SN 	 4 	 NAG 	 SN 	 7
8 	 SVN 	 4 	 NAG 	 SVN 	 8
9 	 SG 	 5 	 GCU 	 SG 	 9

[ bonds ]
; i  j funct  c0  c1
1 	 3 	 1 	 0.560 	 8038.000
3 	 5 	 1 	 0.490 	 8038.000
5 	 7 	 1 	 0.560 	 8038.000
7 	 9 	 1 	 0.490 	 8038.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 3 	 5 	 8 	 42 	 1
3 	 5 	 7 	 8 	 41 	 1
5 	 7 	 9 	 8 	 42 	 1
3 	 5 	 9 	 8 	 47 	 1

[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
1 	 3 	 5 	 7 	 8 	 42 	 1
3 	 5 	 7 	 9 	 8 	 41 	 1
1 	 3 	 5 	 9 	 8 	 47 	 1

[ virtual_sites2 ]
; ai 	 aj 	 ak 	 func 	 a
2 	 1 	 3 	 1 	 0.5
4 	 3 	 5 	 1 	 0.5
6 	 5 	 7 	 1 	 0.5
8 	 7 	 9 	 1 	 0.5

"""
        self.assertMultiLineEqual(expected_itp, self.polysaccharide.to_itp("HA"))

    def test_monomers_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_monomers = """1 	 SG 	 1 	 GCU 	 SG 	 1
2 	 SVG 	 1 	 GCU 	 SVG 	 2
3 	 SN 	 2 	 NAG 	 SN 	 3
4 	 SVN 	 2 	 NAG 	 SVN 	 4
5 	 SG 	 3 	 GCU 	 SG 	 5
6 	 SVG 	 3 	 GCU 	 SVG 	 6
7 	 SN 	 4 	 NAG 	 SN 	 7
8 	 SVN 	 4 	 NAG 	 SVN 	 8
9 	 SG 	 5 	 GCU 	 SG 	 9"""
        self.assertMultiLineEqual(expected_monomers, self.polysaccharide.monomers_to_itp())

    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """1 	 3 	 1 	 0.560 	 8038.000
3 	 5 	 1 	 0.490 	 8038.000
5 	 7 	 1 	 0.560 	 8038.000
7 	 9 	 1 	 0.490 	 8038.000"""
        self.assertMultiLineEqual(expected_bonds, self.polysaccharide.bonds_to_itp())

    def test_angles_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_angles = """[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 3 	 5 	 8 	 42 	 1
3 	 5 	 7 	 8 	 41 	 1
5 	 7 	 9 	 8 	 42 	 1
3 	 5 	 9 	 8 	 47 	 1"""
        self.assertMultiLineEqual(expected_angles, self.polysaccharide.angles_to_itp())

    def test_dihedrals_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_dihedrals = """[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
1 	 3 	 5 	 7 	 8 	 42 	 1
3 	 5 	 7 	 9 	 8 	 41 	 1
1 	 3 	 5 	 9 	 8 	 47 	 1"""
        self.assertMultiLineEqual(expected_dihedrals, self.polysaccharide.dihedrals_to_itp())

    def test_vsites_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_vsites = """[ virtual_sites2 ]
; ai 	 aj 	 ak 	 func 	 a
2 	 1 	 3 	 1 	 0.5
4 	 3 	 5 	 1 	 0.5
6 	 5 	 7 	 1 	 0.5
8 	 7 	 9 	 1 	 0.5"""
        self.assertMultiLineEqual(expected_vsites, self.polysaccharide.vsites_to_itp())
    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {
            'POLYSACCH': ['1', '2', '3', '4', '5', '6', '7', '8', '9'],
                             'POLYSACCH_BEAD': ['1', '3', '5', '7', '9'],
                             'POLYSACCH_VSITE': ['2', '4', '6', '8']
        }
        actual_ndx_dict = self.polysaccharide.to_ndx()
        self.assertDictEqual(expected_ndx_dict, actual_ndx_dict)

    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_str = r"{'name': 'HA', 'potentials': {'BONDING': {'constants': {}, 'parameters': ['r'], 'potential_type': ('BONDED', 'OneBPSBondedPotential'), 'functional_form': 'kb(r-b0)^2'}, 'ANGULAR': {'constants': {}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'OneBPSAnglePotential'), 'functional_form': 'tabular'}, 'DIHEDRAL': {'constants': {}, 'parameters': ['phi'], 'potential_type': ('DIHEDRAL', 'OnebpsDihedralPotential'), 'functional_form': 'tabular'}, 'NONBONDED': {'constants': {}, 'parameters': ['r'], 'potential_type': ('NONBONDED', 'OnebpsNonbondedPotential'), 'functional_form': 'tabulated'}}, 'monomers': {0: {'beads': {0: {'name': 'SG', 'position': array([0., 0., 0.]), 'mass': 175.116, 'charge': 0, 'id': 0, 'diameter': 0}, 1: {'name': 'SVG', 'position': array([0., 0., 1.]), 'mass': 0, 'charge': -1, 'id': 1, 'diameter': 0.384}}, 'monomer ID': 0, 'name': 'GCU', 'internal_bonds': None}, 1: {'beads': {2: {'name': 'SN', 'position': array([3.8, 0. , 0. ]), 'mass': 203.194, 'charge': 0, 'id': 2, 'diameter': 0}, 3: {'name': 'SVN', 'position': array([3.8, 0. , 1. ]), 'mass': 0, 'charge': -1, 'id': 3, 'diameter': 0.384}}, 'monomer ID': 1, 'name': 'NAG', 'internal_bonds': None}, 2: {'beads': {4: {'name': 'SG', 'position': array([5.7  , 3.291, 0.   ]), 'mass': 175.116, 'charge': 0, 'id': 4, 'diameter': 0}, 5: {'name': 'SVG', 'position': array([5.7  , 3.291, 1.   ]), 'mass': 0, 'charge': -1, 'id': 5, 'diameter': 0.384}}, 'monomer ID': 2, 'name': 'GCU', 'internal_bonds': None}, 3: {'beads': {6: {'name': 'SN', 'position': array([3.8  , 6.582, 0.   ]), 'mass': 203.194, 'charge': 0, 'id': 6, 'diameter': 0}, 7: {'name': 'SVN', 'position': array([3.8  , 6.582, 1.   ]), 'mass': 0, 'charge': -1, 'id': 7, 'diameter': 0.384}}, 'monomer ID': 3, 'name': 'NAG', 'internal_bonds': None}, 4: {'beads': {8: {'name': 'SG', 'position': array([0.   , 6.582, 0.   ]), 'mass': 175.116, 'charge': 0, 'id': 8, 'diameter': 0}}, 'monomer ID': 4, 'name': 'GCU', 'internal_bonds': None}}, 'bonds': {0: [2], 2: [0, 4], 4: [2, 6], 6: [4, 8], 8: [6]}}"
        actual_dict = self.polysaccharide.serialize()
        self.assertMultiLineEqual(expected_str, str(actual_dict))
