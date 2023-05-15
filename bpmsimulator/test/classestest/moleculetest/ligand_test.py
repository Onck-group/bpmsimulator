# -*- coding: utf-8 -*-
"""
Script containing OnebpaMultiDomainProtein class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import copy
import networkx as nx
import numpy as np
from openmm import unit
from openmm.vec3 import Vec3
import openmm as mm
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.ligand import Ligand
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
from bpmsimulator.classes.molecule.threebpnnucleicacid import DEFAULT_POTENTIALS
logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class LigandTestCase(unittest.TestCase):
    """Ligand test case"""
    
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        
        self.coord_arrays = [
            np.array(
                [[0.0, 0.0, 1 * 7.8], [0.0, 0.0, 3.9 + 1 * 7.8], [4.5, 0.0, 1 * 7.8]]
            ),
            np.array(
                [[0.0, 0.0, 2 * 7.8], [0.0, 0.0, 3.9 + 2 * 7.8], [4.5, 0.0, 2 * 7.8]]
            ),
        ]
        monomers = {
            0: ThreebpnMonomer.from_position_array("A", self.coord_arrays[1], 0),
            1: ThreebpnMonomer.from_position_array(
                "A", self.coord_arrays[0], 1, bead_start_index=3
            ),
        }
        beads = [*monomers[0].beads, *monomers[1].beads]
        self.beads = {bead.id :bead for bead in beads}
        translated_coord_arrays = [
            
            np.array(
                [[0.0, 2.0, 1 * 7.8], [0.0, 2.0, 3.9 + 1 * 7.8], [4.5, 2.0, 1 * 7.8]]
            ),
            np.array(
                [[0.0, 2.0, 2 * 7.8], [0.0, 2.0, 3.9 + 2 * 7.8], [4.5, 2.0, 2 * 7.8]]
            ),
        ]
        translated_monomers = {
            0: ThreebpnMonomer.from_position_array("A", translated_coord_arrays[1], 0),
            1: ThreebpnMonomer.from_position_array(
                "A", translated_coord_arrays[0], 1, bead_start_index=3
            ),
            
        }
        translated_beads = [*translated_monomers[0].beads, *translated_monomers[1].beads]
        self.translated_beads = {bead.id :bead for bead in translated_beads}
        rotated_coord_arrays = [
            np.array(
                [
                    [0.0, 0.0, -1 * 7.8],
                    [0.0, 0.0, -3.9 - 1 * 7.8],
                    [-4.5, 0.0, -1 * 7.8],
                ]
            ),
            np.array(
                [
                    [0.0, 0.0, -2 * 7.8],
                    [0.0, 0.0, -3.9 - 2 * 7.8],
                    [-4.5, 0.0, -2 * 7.8],
                ]
            ),
        ]
        rotated_monomers = {
            0: ThreebpnMonomer.from_position_array("A", rotated_coord_arrays[1], 0),
            1: ThreebpnMonomer.from_position_array(
                "A", rotated_coord_arrays[0], 1, bead_start_index=3
            ),
        }
        rotated_beads = [*rotated_monomers[0].beads, *rotated_monomers[1].beads]
        self.rotated_beads = {bead.id :bead for bead in rotated_beads}
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 1, 0]), 180
        )
        domain_map = DomainBondMap(adjecency_rep={0: {1: {}},
        1: {2: {}, 3: {}},
        2: {},
        3: {4: {}},
        4: {5: {},},})
        self.bondmap = BondMap(domainmaps={"trial":domain_map},domain_connections={},
                               ignore_dihedrals=["trial"],
                               stacking_interactions=[(2,5)])
        self.potentials = {"3BPNBONDING":DEFAULT_POTENTIALS["BONDING"],
                           "3BPNANGULAR":DEFAULT_POTENTIALS["ANGULAR"],
                           "NONBONDED":DEFAULT_POTENTIALS["NONBONDED"],}
        self.ligand = Ligand("trial", beads=self.beads,
                             bondmap=self.bondmap,
                             potentials=self.potentials,
                             bead_type="3BPN")
        self.translated_ligand = Ligand("trial", beads=self.translated_beads,
                             bondmap=self.bondmap,
                             potentials=self.potentials,
                             bead_type="3BPN")
        self.rotated_ligand = Ligand("trial", beads=self.rotated_beads,
                             bondmap=self.bondmap,
                             potentials=self.potentials,
                             bead_type="3BPN")
    def test_has_same_topology(self):
        """Test expected information is compared.

        Returns
        -------
        None.

        """
        self.assertTrue(self.ligand.has_same_topology(self.ligand))
        self.assertTrue(self.ligand.has_same_topology(self.rotated_ligand))
        self.assertTrue(self.ligand.has_same_topology(self.translated_ligand))

    def test_beads(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.beads, self.ligand.beads)

    def test_bead_index_range(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {"start": 0, "end": 5}
        self.assertDictEqual(expected_dict, self.ligand.bead_index_range)

    def test_particle_positions(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_positions = {
            0: [0.0, 0.0, 15.6],
            1: [0.0, 0.0, 19.5],
            2: [4.5, 0.0, 15.6],
            3: [0.0, 0.0, 7.8],
            4: [0.0, 0.0, 11.7],
            5: [4.5, 0.0, 7.8],
        }
        actual_positions = self.ligand.particle_positions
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
                [0.0, 0.0, 15.6],
                [0.0, 0.0, 19.5],
                [4.5, 0.0, 15.6],
                [0.0, 0.0, 7.8],
                [0.0, 0.0, 11.7],
                [4.5, 0.0, 7.8],
            ]
        )
        np.testing.assert_allclose(
            self.ligand.ordered_particle_positions, expected_positions
        )

    def test_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = {
            0: 100.0,
            1: 100.0,
            2: 100.0,
            3: 100.0,
            4: 100.0,
            5: 100.0,
        }
        actual_masses = self.ligand.particle_masses
        for bead_id, bead_mass in actual_masses.items():
            with self.subTest(bead_id=bead_id):
                self.assertAlmostEqual(expected_masses[bead_id], bead_mass)

    def test_ordered_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = np.array([100, 100, 100, 100, 100, 100, ])
        np.testing.assert_allclose(
            self.ligand.ordered_particle_masses, expected_masses
        )

    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.bondmap.bondmap.adj, self.ligand.bondmap.bondmap.adj)

    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.ligand.potentials.items():
            self.assertDictEqual(
                self.potentials[pot_type].serialize(), potential.serialize()
            )

    def test_bonding_pairs(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1], [1, 2], [1, 3], [3, 4], [4, 5], ]
        self.assertListEqual(expected_list, self.ligand.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
            [0, 1, 2],
            [0, 1, 3],
            [1, 3, 4],
            [2, 1, 3],
            [3, 4, 5],
            
        ]
        self.assertListEqual(expected_list, self.ligand.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
        ]
        self.assertListEqual(expected_list, self.ligand.dihedral_quartets)

    def test_centre_of_mass(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([1.5, 0.0, 13.0])
        actual_position = self.ligand.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position, rtol=1e-5)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([1.5, 0.0, 13.])
        actual_position = self.ligand.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position)

    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 4.5, "y": 0.0, "z": 19.5, "max": 19.5}
        self.assertDictEqual(expected_dict, self.ligand.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 0.0, "y": 0.0, "z": 7.8, "min": 0.0}
        self.assertDictEqual(expected_dict, self.ligand.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([4.5, 0.0, 11.7])
        np.testing.assert_allclose(
            self.ligand.molecule_dimensions, expected_dimensions
        )

    def test_molecule_length(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_length = 12.535549449465707
        actual_length = self.ligand.molecule_length
        self.assertAlmostEqual(expected_length, actual_length)

    def test_translate(self):
        """Test expected information polymer was generated.

        Returns
        -------
        None.

        """
        translated_ligand = self.ligand.translate([0.0, 2.0, 0.0])
        self.assertEqual(self.translated_ligand, translated_ligand)

    def test_translate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.ligand.translate_self([0.0, 2.0, 0.0])
        self.assertEqual(self.translated_ligand, self.ligand)

    def test_rotate(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        rotated_ligand = self.ligand.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_ligand, rotated_ligand)

    def test_rotate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.ligand.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_ligand, self.ligand)

    def test_create_copy(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        ligand_copy = self.ligand.create_copy(
            monomer_id_start=3,
            bead_id_start=5,
            chain_id="A",
            potentials=copy.deepcopy(self.potentials),
        )
        LOGGER.info("Bead IDS: %s", ligand_copy.beads.keys())
        expected_pdb = """ATOM      4  NP  LLL A   4       0.000   0.000  15.600  1.00  0.00
ATOM      5  NR  LLL A   5       0.000   0.000  19.500  1.00  0.00
ATOM      6  NA  LLL A   6       4.500   0.000  15.600  1.00  0.00
ATOM      7  NP  LLL A   7       0.000   0.000   7.800  1.00  0.00
ATOM      8  NR  LLL A   8       0.000   0.000  11.700  1.00  0.00
ATOM      9  NA  LLL A   9       4.500   0.000   7.800  1.00  0.00
CONECT    4    5
CONECT    5    6
CONECT    5    7
CONECT    7    8
CONECT    8    9
TER
"""
        self.assertMultiLineEqual(expected_pdb, ligand_copy.to_pdb())

    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """ATOM      1  NP  LLL A   1       0.000   0.000  15.600  1.00  0.00
ATOM      2  NR  LLL A   2       0.000   0.000  19.500  1.00  0.00
ATOM      3  NA  LLL A   3       4.500   0.000  15.600  1.00  0.00
ATOM      4  NP  LLL A   4       0.000   0.000   7.800  1.00  0.00
ATOM      5  NR  LLL A   5       0.000   0.000  11.700  1.00  0.00
ATOM      6  NA  LLL A   6       4.500   0.000   7.800  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    2    4
CONECT    4    5
CONECT    5    6
TER
"""
        self.assertMultiLineEqual(expected_pdb, self.ligand.to_pdb())

    def test_beads_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """ATOM      1  NP  LLL A   1       0.000   0.000  15.600  1.00  0.00
ATOM      2  NR  LLL A   2       0.000   0.000  19.500  1.00  0.00
ATOM      3  NA  LLL A   3       4.500   0.000  15.600  1.00  0.00
ATOM      4  NP  LLL A   4       0.000   0.000   7.800  1.00  0.00
ATOM      5  NR  LLL A   5       0.000   0.000  11.700  1.00  0.00
ATOM      6  NA  LLL A   6       4.500   0.000   7.800  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.ligand.beads_to_pdb())

    def test_bonds_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """CONECT    1    2
CONECT    2    3
CONECT    2    4
CONECT    4    5
CONECT    5    6"""
        self.assertMultiLineEqual(expected_bonds, self.ligand.bonds_to_pdb())

    def test_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_itp = """[ moleculetype ]
; Name      nrexcl
trial	    3

[ atoms ]
; nr type resnr residue atom cgnr
1 	 NP 	 1 	 LLL 	 NP 	 1
2 	 NR 	 2 	 LLL 	 NR 	 2
3 	 NA 	 3 	 LLL 	 NA 	 3
4 	 NP 	 4 	 LLL 	 NP 	 4
5 	 NR 	 5 	 LLL 	 NR 	 5
6 	 NA 	 6 	 LLL 	 NA 	 6

[ bonds ]
; i  j funct   c0       c1
1 	 2 	 1 	 0.390 	 10000.000
2 	 3 	 1 	 0.586 	 10000.000
2 	 4 	 1 	 0.390 	 10000.000
4 	 5 	 1 	 0.390 	 10000.000
5 	 6 	 1 	 0.586 	 10000.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 1 	 91.100 	 1000.000
1 	 2 	 4 	 1 	 113.100 	 1000.000
2 	 4 	 5 	 1 	 95.200 	 1000.000
3 	 2 	 4 	 1 	 100.800 	 1000.000
4 	 5 	 6 	 1 	 91.100 	 1000.000



[pairs]
; i j type V W
3    6    1    2.706510E+00    1.245558E+00

[exclusions]
;i j
3    6

"""
        self.assertMultiLineEqual(expected_itp, self.ligand.to_itp("trial"))

    def test_beads_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """1 	 NP 	 1 	 LLL 	 NP 	 1
2 	 NR 	 2 	 LLL 	 NR 	 2
3 	 NA 	 3 	 LLL 	 NA 	 3
4 	 NP 	 4 	 LLL 	 NP 	 4
5 	 NR 	 5 	 LLL 	 NR 	 5
6 	 NA 	 6 	 LLL 	 NA 	 6"""
        self.assertMultiLineEqual(expected_beads, self.ligand.beads_to_itp())

    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """1 	 2 	 1 	 0.390 	 10000.000
2 	 3 	 1 	 0.586 	 10000.000
2 	 4 	 1 	 0.390 	 10000.000
4 	 5 	 1 	 0.390 	 10000.000
5 	 6 	 1 	 0.586 	 10000.000"""
        self.assertMultiLineEqual(expected_bonds, self.ligand.bonds_to_itp())

    def test_angles_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_angles = """[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 1 	 91.100 	 1000.000
1 	 2 	 4 	 1 	 113.100 	 1000.000
2 	 4 	 5 	 1 	 95.200 	 1000.000
3 	 2 	 4 	 1 	 100.800 	 1000.000
4 	 5 	 6 	 1 	 91.100 	 1000.000"""
        self.assertMultiLineEqual(expected_angles, self.ligand.angles_to_itp())

    def test_stacking_to_itp(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        expected_nonbonded_params = """[pairs]
; i j type V W
3    6    1    2.706510E+00    1.245558E+00"""
        self.assertMultiLineEqual(
            expected_nonbonded_params, self.ligand.stacking_to_itp()
        )

    def test_stacking_exclusions_to_itp(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        expected_nonbonded_params = """[exclusions]
;i j
3    6"""
        self.assertMultiLineEqual(
            expected_nonbonded_params,
            self.ligand.stacking_exclusions_to_itp(),
        )

    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {
            "CHAIN": ["1", "2", "3", "4", "5", "6", ],
            
        }
        actual_ndx_dict = self.ligand.to_ndx()
        self.assertDictEqual(expected_ndx_dict, actual_ndx_dict)

    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_serialisation = r"{'name': 'trial', 'potentials': {'3BPNBONDING': {'constants': {}, 'parameters': ['r'], 'potential_type': ('BONDED', 'ThreeBPNBondedPotential'), 'functional_form': 'kb(r-b0)^2'}, '3BPNANGULAR': {'constants': {'k_theta': Quantity(value=1000, unit=kilojoule/(mole*radian**2))}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'ThreeBPNAnglePotential'), 'functional_form': 'Harmonic'}, 'NONBONDED': {'constants': {}, 'parameters': ['r'], 'potential_type': ('NONBONDED', 'ThreebpnNonbondedPotential'), 'functional_form': ''}}, 'beads': {0: {'name': 'NP', 'position': array([ 0. ,  0. , 15.6]), 'mass': 100, 'charge': -1.0, 'id': 0, 'diameter': 0.6}, 1: {'name': 'NR', 'position': array([ 0. ,  0. , 19.5]), 'mass': 100, 'charge': 0.0, 'id': 1, 'diameter': 0.6}, 2: {'name': 'NA', 'position': array([ 4.5,  0. , 15.6]), 'mass': 100, 'charge': 0.0, 'id': 2, 'diameter': 0.6}, 3: {'name': 'NP', 'position': array([0. , 0. , 7.8]), 'mass': 100, 'charge': -1.0, 'id': 3, 'diameter': 0.6}, 4: {'name': 'NR', 'position': array([ 0. ,  0. , 11.7]), 'mass': 100, 'charge': 0.0, 'id': 4, 'diameter': 0.6}, 5: {'name': 'NA', 'position': array([4.5, 0. , 7.8]), 'mass': 100, 'charge': 0.0, 'id': 5, 'diameter': 0.6}}, 'bonds': {0: [1], 1: [0, 2, 3], 2: [1], 3: [1, 4], 4: [3, 5], 5: [4]}}"
        self.assertEqual(
            expected_serialisation, str(self.ligand.serialize())
        )
