# -*- coding: utf-8 -*-
"""
Script containing ThreeSPNNucleicAcid class test case.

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
from bpmsimulator.classes.molecule.threespnnucleicacid import ThreeSPNNucleicAcid
from bpmsimulator.classes.monomer.threespnmonomer import ThreespnMonomer
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.potential.threespn.threespnbondedpotential import (
    ThreeSPNBondedPotential,
)
from bpmsimulator.classes.potential.threespn.threespnanglepotential import (
    ThreeSPNAngulePotential,
)
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import (
    ThreeSPNDihedralPotential,
)


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class ThreeSPNNucleicAcidTestCase(unittest.TestCase):
    """Test case for ThreeSPNNucleicAcid."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.coord_arrays = [
            np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 3.9], [4.5, 0.0, 0.0]]),
            np.array(
                [[0.0, 0.0, 1 * 7.8], [0.0, 0.0, 3.9 + 1 * 7.8], [4.5, 0.0, 1 * 7.8]]
            ),
            np.array(
                [[0.0, 0.0, 2 * 7.8], [0.0, 0.0, 3.9 + 2 * 7.8], [4.5, 0.0, 2 * 7.8]]
            ),
        ]

        self.monomers = {
            0: ThreespnMonomer.from_position_array("A", self.coord_arrays[2], 0),
            1: ThreespnMonomer.from_position_array(
                "A", self.coord_arrays[1], 1, bead_start_index=3
            ),
            2: ThreespnMonomer.from_position_array(
                "A", self.coord_arrays[0], 2, bead_start_index=6
            ),
        }

        translated_coord_arrays = [
            np.array([[0.0, 2.0, 0.0], [0.0, 2.0, 3.9], [4.5, 2.0, 0.0]]),
            np.array(
                [[0.0, 2.0, 1 * 7.8], [0.0, 2.0, 3.9 + 1 * 7.8], [4.5, 2.0, 1 * 7.8]]
            ),
            np.array(
                [[0.0, 2.0, 2 * 7.8], [0.0, 2.0, 3.9 + 2 * 7.8], [4.5, 2.0, 2 * 7.8]]
            ),
        ]
        self.translated_monomers = {
            0: ThreespnMonomer.from_position_array("A", translated_coord_arrays[2], 0),
            1: ThreespnMonomer.from_position_array(
                "A", translated_coord_arrays[1], 1, bead_start_index=3
            ),
            2: ThreespnMonomer.from_position_array(
                "A", translated_coord_arrays[0], 2, bead_start_index=6
            ),
        }
        rotated_coord_arrays = [
            np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -3.9], [-4.5, 0.0, 0.0]]),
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
        self.rotated_monomers = {
            0: ThreespnMonomer.from_position_array("A", rotated_coord_arrays[2], 0),
            1: ThreespnMonomer.from_position_array(
                "A", rotated_coord_arrays[1], 1, bead_start_index=3
            ),
            2: ThreespnMonomer.from_position_array(
                "A", rotated_coord_arrays[0], 2, bead_start_index=6
            ),
        }
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 1, 0]), 180
        )
        self.bondmap = BondMap(
            {
                0: {1: {}},
                1: {2: {}, 3: {}},
                2: {},
                3: {4: {}},
                4: {5: {}, 6: {}},
                5: {},
                6: {7: {}},
                7: {8: {}},
                8: {},
            }
        )
        self.potentials = {
            "BONDING": ThreeSPNBondedPotential(),
            "ANGULAR": ThreeSPNAngulePotential(),
            "DIHEDRAL": ThreeSPNDihedralPotential(),
        }
        self.nucleicacid = ThreeSPNNucleicAcid(
            "A3",
            monomers=self.monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            chain_id=0,
            molecule_id=0,
            update_potential_values=True,
        )
        self.translated_nucleicacid = ThreeSPNNucleicAcid(
            "A3",
            monomers=self.translated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            chain_id=0,
            molecule_id=0,
        )
        self.rotated_nucleicacid = ThreeSPNNucleicAcid(
            "A3",
            monomers=self.rotated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            chain_id=0,
            molecule_id=0,
        )
        self.beads = {}
        for monomer in self.monomers.values():
            self.beads.update({bead.id: bead for bead in monomer.beads})

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.potentials
        del self.nucleicacid
        del self.translated_nucleicacid
        del self.rotated_nucleicacid

    def test_monomers(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.nucleicacid.monomers)

    def test_has_same_topology(self):
        """Test expected information is compared.

        Returns
        -------
        None.

        """
        self.assertTrue(self.nucleicacid.has_same_topology(self.nucleicacid))
        self.assertTrue(self.nucleicacid.has_same_topology(self.rotated_nucleicacid))
        self.assertTrue(self.nucleicacid.has_same_topology(self.translated_nucleicacid))

    def test_beads(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.beads, self.nucleicacid.beads)

    def test_bead_index_range(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {"start": 0, "end": 8}
        self.assertDictEqual(expected_dict, self.nucleicacid.bead_index_range)

    def test_residues(self):
        """Test expected infomration is stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.nucleicacid.residues())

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
            6: [0.0, 0.0, 0.0],
            7: [0.0, 0.0, 3.9],
            8: [4.5, 0.0, 0.0],
        }
        actual_positions = self.nucleicacid.particle_positions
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
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 3.9],
                [4.5, 0.0, 0.0],
            ]
        )
        np.testing.assert_allclose(
            self.nucleicacid.ordered_particle_positions, expected_positions
        )

    def test_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = {
            0: 94.97,
            1: 83.11,
            2: 134.1,
            3: 94.97,
            4: 83.11,
            5: 134.1,
            6: 94.97,
            7: 83.11,
            8: 134.1,
        }
        actual_masses = self.nucleicacid.particle_masses
        for bead_id, bead_mass in actual_masses.items():
            with self.subTest(bead_id=bead_id):
                self.assertAlmostEqual(expected_masses[bead_id], bead_mass)

    def test_ordered_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = np.array(
            [94.97, 83.11, 134.1, 94.97, 83.11, 134.1, 94.97, 83.11, 134.1]
        )
        np.testing.assert_allclose(
            self.nucleicacid.ordered_particle_masses, expected_masses
        )

    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.bondmap.bondmap.adj, self.nucleicacid.bondmap.bondmap.adj)

    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.nucleicacid.potentials.items():
            self.assertDictEqual(
                self.potentials[pot_type].serialize(), potential.serialize()
            )

    def test_bonding_pairs(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1], [1, 2], [1, 3], [3, 4], [4, 5], [4, 6], [6, 7], [7, 8]]
        self.assertListEqual(expected_list, self.nucleicacid.bonding_pairs)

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
            [3, 4, 6],
            [4, 6, 7],
            [5, 4, 6],
            [6, 7, 8],
        ]
        self.assertListEqual(expected_list, self.nucleicacid.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
            [0, 1, 3, 4],
            [1, 3, 4, 5],
            [1, 3, 4, 6],
            [2, 1, 3, 4],
            [3, 4, 6, 7],
            [4, 6, 7, 8],
            [5, 4, 6, 7],
        ]
        self.assertListEqual(expected_list, self.nucleicacid.dihedral_quartets)

    def test_backbone_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
            [0, 1, 3, 4],
            [1, 3, 4, 6],
            [3, 4, 6, 7],
        ]
        self.assertListEqual(expected_list, self.nucleicacid.backbone_dihedral_quartets)

    def test_openmm_topology_chain(self):
        """Test expected topolgy is produced.

        Returns
        -------
        None.

        """
        actual_topology, actual_chain = self.nucleicacid.openmm_topology_chain
        self.assertEqual(3, len(list(actual_topology.residues())))
        self.assertEqual(9, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(3, len(list(actual_chain.residues())))
        self.assertEqual(9, len(list(actual_chain.atoms())))
        self.assertEqual(8, len(list(actual_topology.bonds())))

    def test_update_potentials(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            8, self.nucleicacid.potentials["BONDING"].openmm_potential.getNumBonds()
        )
        self.assertEqual(
            9, self.nucleicacid.potentials["ANGULAR"].openmm_potential.getNumAngles()
        )
        self.assertEqual(
            3, self.nucleicacid.potentials["DIHEDRAL"].openmm_potential.getNumTorsions()
        )
        with self.assertRaises(KeyError):
            self.assertEqual(
                5,
                self.nucleicacid.potentials[
                    "DISPERSION"
                ].openmm_potential.getNumParticles(),
            )
        with self.assertRaises(KeyError):
            self.assertEqual(
                5,
                self.nucleicacid.potentials[
                    "COULOMB"
                ].openmm_potential.getNumParticles(),
            )

    def test__update_angle_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """

        self.assertEqual(
            9, self.nucleicacid.potentials["ANGULAR"].openmm_potential.getNumAngles()
        )
        expected_potential = """"""

    def test__update_bond_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """
        LOGGER.info(
            "Potential XML: %s",
            mm.XmlSerializer.serialize(self.potentials["BONDING"].openmm_potential),
        )
        LOGGER.info(
            "Protein Potential XML: %s",
            mm.XmlSerializer.serialize(
                self.nucleicacid.potentials["BONDING"].openmm_potential
            ),
        )

        self.assertEqual(
            8, self.nucleicacid.potentials["BONDING"].openmm_potential.getNumBonds()
        )

    def test__update_dihedral_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """

        self.assertEqual(
            3, self.nucleicacid.potentials["DIHEDRAL"].openmm_potential.getNumTorsions()
        )

    @unittest.skip("Not implemented")
    def test__update_coulomb_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """

        expected_xml = """
"""
        LOGGER.info(
            "Potential XML: %s",
            mm.XmlSerializer.serialize(
                self.protein.potentials["COULOMB"].openmm_potential
            ),
        )
        self.assertEqual(
            5, self.nucleicacid.potentials["COULOMB"].openmm_potential.getNumParticles()
        )
        self.assertEqual(
            9,
            self.nucleicacid.potentials["COULOMB"].openmm_potential.getNumExclusions(),
        )
        self.assertMultiLineEqual(
            expected_xml,
            mm.XmlSerializer.serialize(
                self.protein.potentials["COULOMB"].openmm_potential
            ),
        )

    @unittest.skip("Not implemented")
    def test__update_dispersion_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """
        expected_xml = """
"""
        self.assertEqual(
            5,
            self.nucleicacid.potentials[
                "DISPERSION"
            ].openmm_potential.getNumParticles(),
        )
        self.assertEqual(
            9,
            self.nucleicacid.potentials[
                "DISPERSION"
            ].openmm_potential.getNumExclusions(),
        )
        self.assertMultiLineEqual(
            expected_xml,
            mm.XmlSerializer.serialize(
                self.protein.potentials["DISPERSION"].openmm_potential
            ),
        )

    def test_openmm_chain_positions(self):
        """Test expected positions are returned.

        Returns
        -------
        None.

        """
        expected_positions = [
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=15.6), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=19.5), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=4.5, y=0.0, z=15.6), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=7.8), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=11.7), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=4.5, y=0.0, z=7.8), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=0.0), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=3.9), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=4.5, y=0.0, z=0.0), unit=unit.angstrom),
        ]
        self.assertListEqual(
            expected_positions, self.nucleicacid.openmm_chain_positions
        )

    def test_centre_of_mass(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([1.933019, 0.0, 8.838276])
        actual_position = self.nucleicacid.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position, rtol=1e-5)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([1.5, 0.0, 9.1])
        actual_position = self.nucleicacid.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position)

    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 4.5, "y": 0.0, "z": 19.5, "max": 19.5}
        self.assertDictEqual(expected_dict, self.nucleicacid.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 0.0, "y": 0.0, "z": 0.0, "min": 0.0}
        self.assertDictEqual(expected_dict, self.nucleicacid.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([4.5, 0.0, 19.5])
        np.testing.assert_allclose(
            self.nucleicacid.molecule_dimensions, expected_dimensions
        )

    def test_molecule_length(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_length = 22.374
        actual_length = self.nucleicacid.molecule_length
        self.assertAlmostEqual(expected_length, actual_length)

    def test_translate(self):
        """Test expected information polymer was generated.

        Returns
        -------
        None.

        """
        translated_nucleicacid = self.nucleicacid.translate([0.0, 2.0, 0.0])
        self.assertEqual(self.translated_nucleicacid, translated_nucleicacid)

    def test_translate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.nucleicacid.translate_self([0.0, 2.0, 0.0])
        self.assertEqual(self.translated_nucleicacid, self.nucleicacid)

    def test_rotate(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        rotated_nucleicacid = self.nucleicacid.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_nucleicacid, rotated_nucleicacid)

    def test_rotate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.nucleicacid.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_nucleicacid, self.nucleicacid)

    def test_create_copy(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        nucleicacid_copy = self.nucleicacid.create_copy(
            monomer_id_start=3,
            bead_id_start=5,
            chain_id=1,
            potentials=copy.deepcopy(self.potentials),
        )
        LOGGER.info("Bead IDS: %s", nucleicacid_copy.beads.keys())
        actual_topology, actual_chain = nucleicacid_copy.openmm_topology_chain
        self.assertEqual(3, len(list(actual_topology.residues())))
        self.assertEqual(9, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(3, len(list(actual_chain.residues())))
        self.assertEqual(9, len(list(actual_chain.atoms())))
        self.assertEqual(8, len(list(actual_topology.bonds())))
        expected_pdb = """ATOM      6  P   A       3       0.000   0.000  15.600  1.00  0.00
ATOM      7  S   A       3       0.000   0.000  19.500  1.00  0.00
ATOM      8  A   A       3       4.500   0.000  15.600  1.00  0.00
ATOM      9  P   A       4       0.000   0.000   7.800  1.00  0.00
ATOM     10  S   A       4       0.000   0.000  11.700  1.00  0.00
ATOM     11  A   A       4       4.500   0.000   7.800  1.00  0.00
ATOM     12  P   A       5       0.000   0.000   0.000  1.00  0.00
ATOM     13  S   A       5       0.000   0.000   3.900  1.00  0.00
ATOM     14  A   A       5       4.500   0.000   0.000  1.00  0.00
CONECT    6    7
CONECT    7    8
CONECT    7    9
CONECT    9   10
CONECT   10   11
CONECT   10   12
CONECT   12   13
CONECT   13   14
TER
"""
        self.assertMultiLineEqual(expected_pdb, nucleicacid_copy.to_pdb())

    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """ATOM      1  P   A       0       0.000   0.000  15.600  1.00  0.00
ATOM      2  S   A       0       0.000   0.000  19.500  1.00  0.00
ATOM      3  A   A       0       4.500   0.000  15.600  1.00  0.00
ATOM      4  P   A       1       0.000   0.000   7.800  1.00  0.00
ATOM      5  S   A       1       0.000   0.000  11.700  1.00  0.00
ATOM      6  A   A       1       4.500   0.000   7.800  1.00  0.00
ATOM      7  P   A       2       0.000   0.000   0.000  1.00  0.00
ATOM      8  S   A       2       0.000   0.000   3.900  1.00  0.00
ATOM      9  A   A       2       4.500   0.000   0.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    2    4
CONECT    4    5
CONECT    5    6
CONECT    5    7
CONECT    7    8
CONECT    8    9
TER
"""
        self.assertMultiLineEqual(expected_pdb, self.nucleicacid.to_pdb())

    def test_beads_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """ATOM      1  P   A       0       0.000   0.000  15.600  1.00  0.00
ATOM      2  S   A       0       0.000   0.000  19.500  1.00  0.00
ATOM      3  A   A       0       4.500   0.000  15.600  1.00  0.00
ATOM      4  P   A       1       0.000   0.000   7.800  1.00  0.00
ATOM      5  S   A       1       0.000   0.000  11.700  1.00  0.00
ATOM      6  A   A       1       4.500   0.000   7.800  1.00  0.00
ATOM      7  P   A       2       0.000   0.000   0.000  1.00  0.00
ATOM      8  S   A       2       0.000   0.000   3.900  1.00  0.00
ATOM      9  A   A       2       4.500   0.000   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.nucleicacid.beads_to_pdb())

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
CONECT    5    6
CONECT    5    7
CONECT    7    8
CONECT    8    9"""
        self.assertMultiLineEqual(expected_bonds, self.nucleicacid.bonds_to_pdb())

    def test_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_itp = """[ moleculetype ]
; Name      nrexcl
Nup49	    3

[ atoms ]
; nr type resnr residue atom cgnr
1 	 P 	 1 	 A 	 P 	 1
2 	 S 	 1 	 A 	 S 	 2
3 	 A 	 1 	 A 	 A 	 3
4 	 P 	 2 	 A 	 P 	 4
5 	 S 	 2 	 A 	 S 	 5
6 	 A 	 2 	 A 	 A 	 6
7 	 P 	 3 	 A 	 P 	 7
8 	 S 	 3 	 A 	 S 	 8
9 	 A 	 3 	 A 	 A 	 9

[ bonds ]
; i  j funct   c0       c1
1 	 2 	 8 	 50 	 1.000
2 	 3 	 8 	 52 	 1.000
2 	 4 	 8 	 51 	 1.000
4 	 5 	 8 	 50 	 1.000
5 	 6 	 8 	 52 	 1.000
5 	 7 	 8 	 51 	 1.000
7 	 8 	 8 	 50 	 1.000
8 	 9 	 8 	 52 	 1.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 1 	 103.530 	 200.000
1 	 2 	 4 	 1 	 120.150 	 200.000
2 	 4 	 5 	 1 	 94.490 	 200.000
3 	 2 	 4 	 1 	 112.070 	 200.000
4 	 5 	 6 	 1 	 103.530 	 200.000
4 	 5 	 7 	 1 	 120.150 	 200.000
5 	 7 	 8 	 1 	 94.490 	 200.000
6 	 5 	 7 	 1 	 112.070 	 200.000
7 	 8 	 9 	 1 	 103.530 	 200.000

[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
1 	 2 	 4 	 5 	 8 	 50 	 1
2 	 4 	 5 	 7 	 8 	 51 	 1
4 	 5 	 7 	 8 	 8 	 50 	 1

"""
        self.assertMultiLineEqual(expected_itp, self.nucleicacid.to_itp("Nup49"))

    def test_monomers_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_monomers = """1 	 P 	 1 	 A 	 P 	 1
2 	 S 	 1 	 A 	 S 	 2
3 	 A 	 1 	 A 	 A 	 3
4 	 P 	 2 	 A 	 P 	 4
5 	 S 	 2 	 A 	 S 	 5
6 	 A 	 2 	 A 	 A 	 6
7 	 P 	 3 	 A 	 P 	 7
8 	 S 	 3 	 A 	 S 	 8
9 	 A 	 3 	 A 	 A 	 9"""
        self.assertMultiLineEqual(expected_monomers, self.nucleicacid.monomers_to_itp())

    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """1 	 2 	 8 	 50 	 1.000
2 	 3 	 8 	 52 	 1.000
2 	 4 	 8 	 51 	 1.000
4 	 5 	 8 	 50 	 1.000
5 	 6 	 8 	 52 	 1.000
5 	 7 	 8 	 51 	 1.000
7 	 8 	 8 	 50 	 1.000
8 	 9 	 8 	 52 	 1.000"""
        self.assertMultiLineEqual(expected_bonds, self.nucleicacid.bonds_to_itp())

    def test_angles_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_angles = """1 	 2 	 3 	 1 	 103.530 	 200.000
1 	 2 	 4 	 1 	 120.150 	 200.000
2 	 4 	 5 	 1 	 94.490 	 200.000
3 	 2 	 4 	 1 	 112.070 	 200.000
4 	 5 	 6 	 1 	 103.530 	 200.000
4 	 5 	 7 	 1 	 120.150 	 200.000
5 	 7 	 8 	 1 	 94.490 	 200.000
6 	 5 	 7 	 1 	 112.070 	 200.000
7 	 8 	 9 	 1 	 103.530 	 200.000"""
        self.assertMultiLineEqual(expected_angles, self.nucleicacid.angles_to_itp())

    def test_dihedrals_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_dihedrals = """1 	 2 	 4 	 5 	 8 	 50 	 1
2 	 4 	 5 	 7 	 8 	 51 	 1
4 	 5 	 7 	 8 	 8 	 50 	 1"""
        self.assertMultiLineEqual(
            expected_dihedrals, self.nucleicacid.dihedrals_to_itp()
        )

    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {"CHAIN": ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        actual_ndx_dict = self.nucleicacid.to_ndx()
        self.assertDictEqual(expected_ndx_dict, actual_ndx_dict)

    def test_to_topology(self):
        """Test expected topology is produced.

        Returns
        -------
        None.

        """
        actual_topology = self.nucleicacid.to_topology()
        self.assertEqual(3, len(list(actual_topology.residues())))
        self.assertEqual(9, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(8, len(list(actual_topology.bonds())))

    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_serialisation = r"{'name': 'A3', 'potentials': {'BONDING': {'constants': {'k_b': Quantity(value=0.6, unit=kilojoule/(angstrom**2*mole))}, 'parameters': ['r'], 'potential_type': ('BONDED', 'ThreeSPNBondPotential'), 'functional_form': 'k_b * (r - r0)^2 + 100 * k_b * (r- r0)^4'}, 'ANGULAR': {'constants': {'k_theta': Quantity(value=200, unit=kilojoule/(mole*radian**2))}, 'parameters': ['theta'], 'potential_type': ('BONDED', 'ThreeSPNAnglePotential'), 'functional_form': 'Harmonic'}, 'DIHEDRAL': {'constants': {}, 'parameters': ['phi'], 'potential_type': ('BONDED', 'ThreeSPNDihedralPotential'), 'functional_form': '-k_phi * exp(- (theta- phi_0)^2/(2 * sigma^2))'}}, 'monomers': {0: {'beads': {0: {'name': 'P', 'position': array([ 0. ,  0. , 15.6]), 'mass': 94.97, 'charge': -0.6, 'id': 0, 'diameter': 4.5}, 1: {'name': 'S', 'position': array([ 0. ,  0. , 19.5]), 'mass': 83.11, 'charge': 0.0, 'id': 1, 'diameter': 6.4}, 2: {'name': 'A', 'position': array([ 4.5,  0. , 15.6]), 'mass': 134.1, 'charge': 0.0, 'id': 2, 'diameter': 5.4}}, 'monomer ID': 0, 'residue': 'A', 'chain_position': 0, 'internal_bonds': None}, 1: {'beads': {3: {'name': 'P', 'position': array([0. , 0. , 7.8]), 'mass': 94.97, 'charge': -0.6, 'id': 3, 'diameter': 4.5}, 4: {'name': 'S', 'position': array([ 0. ,  0. , 11.7]), 'mass': 83.11, 'charge': 0.0, 'id': 4, 'diameter': 6.4}, 5: {'name': 'A', 'position': array([4.5, 0. , 7.8]), 'mass': 134.1, 'charge': 0.0, 'id': 5, 'diameter': 5.4}}, 'monomer ID': 1, 'residue': 'A', 'chain_position': 1, 'internal_bonds': None}, 2: {'beads': {6: {'name': 'P', 'position': array([0., 0., 0.]), 'mass': 94.97, 'charge': -0.6, 'id': 6, 'diameter': 4.5}, 7: {'name': 'S', 'position': array([0. , 0. , 3.9]), 'mass': 83.11, 'charge': 0.0, 'id': 7, 'diameter': 6.4}, 8: {'name': 'A', 'position': array([4.5, 0. , 0. ]), 'mass': 134.1, 'charge': 0.0, 'id': 8, 'diameter': 5.4}}, 'monomer ID': 2, 'residue': 'A', 'chain_position': 2, 'internal_bonds': None}}, 'bonds': {0: [1], 1: [0, 2, 3], 2: [1], 3: [1, 4], 4: [3, 5, 6], 5: [4], 6: [4, 7], 7: [6, 8], 8: [7]}}"
        self.assertEqual(expected_serialisation, str(self.nucleicacid.serialize()))
