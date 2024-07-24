# -*- coding: utf-8 -*-
"""
Script containing Onebpacrowder class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import copy
import numpy as np
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.monomer.crowdermonomer import CrowderMonomer
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.molecule.crowder import Crowder, DEFAULT_POTENTIALS


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class CrowderTestCase(unittest.TestCase):
    """Test case for Onebpadomain class."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.monomers = {
            0: CrowderMonomer("PEG", [0.0, 0.0, 0.0], 0, 1),
            1: CrowderMonomer("PEG", [3.800, 0.0, 0.0], 1, 2),
            2: CrowderMonomer("PEG", [5.700, 3.291, 0.0], 2, 3),
            3: CrowderMonomer("PEG", [3.800, 6.582, 0.0], 3, 4),
            4: CrowderMonomer("PEG", [0.0, 6.582, 0.0], 4, 5),
        }
        self.translated_monomers = {
            0: CrowderMonomer("PEG", [0.0, 0.0, 3.0], 0, 1),
            1: CrowderMonomer("PEG", [3.800, 0.0, 3.0], 1, 2),
            2: CrowderMonomer("PEG", [5.700, 3.291, 3.0], 2, 3),
            3: CrowderMonomer("PEG", [3.800, 6.582, 3.0], 3, 4),
            4: CrowderMonomer("PEG", [0.0, 6.582, 3.0], 4, 5),
        }
        self.rotated_monomers = {
            0: CrowderMonomer("PEG", [0.0, 0.0, 0.0], 0, 1),
            1: CrowderMonomer("PEG", [-3.800, 0.0, 0.0], 1, 2),
            2: CrowderMonomer("PEG", [-5.700, -3.291, 0.0], 2, 3),
            3: CrowderMonomer("PEG", [-3.800, -6.582, 0.0], 3, 4),
            4: CrowderMonomer("PEG", [0.0, -6.582, 0.0], 4, 5),
        }

        self.beads = {
            self.monomers[i].beads[0].id: self.monomers[i].beads[0]
            for i in self.monomers.keys()
        }
        self.bondmap = DomainBondMap({0: {1: {}}, 1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {}})
        self.potentials = DEFAULT_POTENTIALS
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 0, 1]), 180
        )
        self.crowder = Crowder(
            "PEG5",
            monomers=self.monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.translated_crowder = Crowder(
            "PEG5",
            monomers=self.translated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.rotated_crowder = Crowder(
            "PEG5",
            monomers=self.rotated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.potentials
        
    def test_has_same_topology(self):
        """Test expected information is compared.

        Returns
        -------
        None.

        """
        self.assertTrue(self.crowder.has_same_topology(self.crowder))
        self.assertTrue(self.crowder.has_same_topology(self.rotated_crowder))
        self.assertTrue(self.crowder.has_same_topology(self.translated_crowder))

    def test_monomers(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.crowder.monomers)

    def test_beads(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.beads, self.crowder.beads)

    def test_bead_index_range(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {"start": 0, "end": 4}
        self.assertDictEqual(expected_dict, self.crowder.bead_index_range)

    def test_particle_positions(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_positions = {
            0: [0.0, 0.0, 0.0],
            1: [3.800, 0.0, 0.0],
            2: [5.700, 3.291, 0.0],
            3: [3.800, 6.582, 0.0],
            4: [0.0, 6.582, 0.0],
        }
        actual_positions = self.crowder.particle_positions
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
                [3.800, 0.0, 0.0],
                [5.700, 3.291, 0.0],
                [3.800, 6.582, 0.0],
                [0.0, 6.582, 0.0],
            ]
        )
        np.testing.assert_allclose(
            self.crowder.ordered_particle_positions, expected_positions
        )

    def test_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = {0: 88, 1: 88, 2: 88, 3: 88, 4: 88}
        actual_masses = self.crowder.particle_masses
        for bead_id, bead_mass in actual_masses.items():
            with self.subTest(bead_id=bead_id):
                self.assertAlmostEqual(expected_masses[bead_id], bead_mass)

    def test_ordered_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = np.array([88, 88, 88, 88, 88])
        np.testing.assert_allclose(
            self.crowder.ordered_particle_masses, expected_masses
        )

    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.bondmap.bondmap.adj, self.crowder.bondmap.bondmap.adj)

    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.crowder.potentials.items():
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
            [0, 1],
            [1, 2],
            [2, 3],
            [
                3,
                4,
            ],
        ]
        self.assertListEqual(expected_list, self.crowder.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1, 2], [1, 2, 3], [2, 3, 4]]
        self.assertListEqual(expected_list, self.crowder.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1, 2, 3], [1, 2, 3, 4]]
        self.assertListEqual(expected_list, self.crowder.dihedral_quartets)

    def test_centre_of_mass(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.66, 3.291, 0.0])
        actual_position = self.crowder.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.66, 3.291, 0.0])
        actual_position = self.crowder.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position)

    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 5.7, "y": 6.582, "z": 0.0, "max": 6.582}
        self.assertDictEqual(expected_dict, self.crowder.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 0.0, "y": 0.0, "z": 0.0, "min": 0.0}
        self.assertDictEqual(expected_dict, self.crowder.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([5.7, 6.582, 0.0])
        np.testing.assert_allclose(
            self.crowder.molecule_dimensions, expected_dimensions
        )

    def test_molecule_length(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_length = 8.707050246782776
        actual_length = self.crowder.molecule_length
        self.assertAlmostEqual(expected_length, actual_length)

    def test_translate(self):
        """Test expected information polymer was generated.

        Returns
        -------
        None.

        """
        translated_crowder = self.crowder.translate([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_crowder, translated_crowder)

    def test_translate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.crowder.translate_self([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_crowder, self.crowder)

    def test_rotate(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        rotated_crowder = self.crowder.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_crowder, rotated_crowder)

    def test_rotate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.crowder.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_crowder, self.crowder)

    def test_create_copy(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        crowder_copy = self.crowder.create_copy(
            bead_id_start=5,
            monomer_id_start=5,
            chain_id="A",
            potentials=copy.deepcopy(self.potentials),
        )

        expected_pdb = """ATOM      6 PEG  PEG A   1       0.000   0.000   0.000  1.00  0.00
ATOM      7 PEG  PEG A   2       3.800   0.000   0.000  1.00  0.00
ATOM      8 PEG  PEG A   3       5.700   3.291   0.000  1.00  0.00
ATOM      9 PEG  PEG A   4       3.800   6.582   0.000  1.00  0.00
ATOM     10 PEG  PEG A   5       0.000   6.582   0.000  1.00  0.00
CONECT    6    7
CONECT    7    8
CONECT    8    9
CONECT    9   10
TER
"""
        self.assertEqual(expected_pdb, crowder_copy.to_pdb())

    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """ATOM      1 PEG  PEG A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2 PEG  PEG A   2       3.800   0.000   0.000  1.00  0.00
ATOM      3 PEG  PEG A   3       5.700   3.291   0.000  1.00  0.00
ATOM      4 PEG  PEG A   4       3.800   6.582   0.000  1.00  0.00
ATOM      5 PEG  PEG A   5       0.000   6.582   0.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5
TER
"""
        self.assertEqual(expected_pdb, self.crowder.to_pdb())

    def test_beads_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """ATOM      1 PEG  PEG A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2 PEG  PEG A   2       3.800   0.000   0.000  1.00  0.00
ATOM      3 PEG  PEG A   3       5.700   3.291   0.000  1.00  0.00
ATOM      4 PEG  PEG A   4       3.800   6.582   0.000  1.00  0.00
ATOM      5 PEG  PEG A   5       0.000   6.582   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.crowder.beads_to_pdb())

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
        self.assertMultiLineEqual(expected_bonds, self.crowder.bonds_to_pdb())

    def test_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_itp = """[ moleculetype ]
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
        self.assertMultiLineEqual(expected_itp, self.crowder.to_itp("PEG5"))
        
    def test_monomers_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_monomers = """1 	 PEG 	 1 	 PEG 	 PEG 	 1
2 	 PEG 	 2 	 PEG 	 PEG 	 2
3 	 PEG 	 3 	 PEG 	 PEG 	 3
4 	 PEG 	 4 	 PEG 	 PEG 	 4
5 	 PEG 	 5 	 PEG 	 PEG 	 5"""
        self.assertMultiLineEqual(expected_monomers, self.crowder.monomers_to_itp())

    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """1 	 2 	 1 	 0.600 	 10000.000
2 	 3 	 1 	 0.600 	 10000.000
3 	 4 	 1 	 0.600 	 10000.000
4 	 5 	 1 	 0.600 	 10000.000"""
        self.assertMultiLineEqual(expected_bonds, self.crowder.bonds_to_itp())


    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {
            "CHAIN": ["1", "2", "3", "4", "5"],
        }
        actual_ndx_dict = self.crowder.to_ndx()
        self.assertDictEqual(expected_ndx_dict, actual_ndx_dict)

    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_str = r"{'name': 'PEG5', 'potentials': {'CROWDERBONDING': {'constants': {'kb': Quantity(value=10000, unit=kilojoule/(nanometer**2*mole)), 'b0': Quantity(value=0.6, unit=nanometer)}, 'parameters': ['r'], 'potential_type': ('BONDED', 'UniformHarmonicBondPotential'), 'functional_form': 'kb(r-b0)^2'}}, 'beads': {0: {'name': 'PEG', 'position': array([0., 0., 0.]), 'mass': 88, 'charge': 0.0, 'id': 0, 'diameter': 0.6}, 1: {'name': 'PEG', 'position': array([3.8, 0. , 0. ]), 'mass': 88, 'charge': 0.0, 'id': 1, 'diameter': 0.6}, 2: {'name': 'PEG', 'position': array([5.7  , 3.291, 0.   ]), 'mass': 88, 'charge': 0.0, 'id': 2, 'diameter': 0.6}, 3: {'name': 'PEG', 'position': array([3.8  , 6.582, 0.   ]), 'mass': 88, 'charge': 0.0, 'id': 3, 'diameter': 0.6}, 4: {'name': 'PEG', 'position': array([0.   , 6.582, 0.   ]), 'mass': 88, 'charge': 0.0, 'id': 4, 'diameter': 0.6}}, 'bonds': {0: [1], 1: [0, 2], 2: [1, 3], 3: [2, 4], 4: [3]}}"
        actual_dict = self.crowder.serialize()
        self.assertMultiLineEqual(expected_str, str(actual_dict))

