# -*- coding: utf-8 -*-
"""
Script containing OneBPSMonomer class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonomer
from openmm import unit
from openmm.vec3 import Vec3

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBPSMonomerTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.monomer = OnebpsMonomer.from_position_array("G", [[5.7, 3.291,0]], 2)
        self.translated_monomer =  OnebpsMonomer.from_position_array("G", [[5.7, 3.291,3.0]], 2)
        self.rotated_monomer = OnebpsMonomer.from_position_array("G", [[-5.7, 3.291,0]], 2)
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 1, 0]), 180
        )
    def test_id(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        self.assertEqual(2, self.monomer.monomer_id)

    def test_self(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        expected_string = (
            "OnebpsMonomer(GCU, [Particle(SG, 0, position=[5.7   3.291 0.   ], mass=175.116, charge=0,diameter=0, hydrophobicity=0)], 2, A)\n"
        )
        self.assertEqual(expected_string, repr(self.monomer))
        self.assertEqual("1BPS", self.monomer.monomer_type)
        self.assertNotEqual(None, self.monomer)

    def test_beads(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_beads = [
            Particle(
                "SG",
                0,
                position=[5.7, 3.291, 0.0],
                mass=175.116,
                charge=0,
                element="SG",
                diameter=0,
                hydrophobicity=0.0,
            )
        ]
        actual_beads = self.monomer.beads
        LOGGER.info("actual_bead: %s", actual_beads[0].serialize())
        LOGGER.info("expected_bead: %s", expected_beads[0].serialize())
        self.assertEqual(expected_beads[0], actual_beads[0])
        self.assertListEqual(expected_beads, actual_beads)

    def test_ordered_beads(self):
        """Test expected property value.

        Returns
        -------
        None.5.7, 3.291,

        """
        expected_beads = [
            Particle(
                "SG",
                0,
                position=[5.7, 3.291, 0.0],
                mass=175.116,
                charge=0,
                element="SG",
                diameter=0,
                hydrophobicity=0.0,
            )
        ]
        actual_beads = self.monomer.ordered_beads
        self.assertEqual(expected_beads[0], actual_beads[0])
        self.assertListEqual(expected_beads, actual_beads)

    def test_masses(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        self.assertDictEqual({0: 175.116}, self.monomer.masses)

    def test_ordered_masses(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        self.assertListEqual([175.116], self.monomer.ordered_masses)

    def test_positions(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_dict = {0: np.array([5.7, 3.291, 0.0])}
        actual_dict = self.monomer.positions
        for key, value in actual_dict.items():
            with self.subTest(key=key):
                np.testing.assert_allclose(value, expected_dict[key])

    def test_ordered_positions(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_list = [np.array([5.7, 3.291, 0.0])]
        np.testing.assert_allclose(self.monomer.ordered_positions, expected_list)

    def test_ordered_positions_as_quantities(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_quantities = [
            unit.Quantity(value=Vec3(5.7, 3.291, 0.0), unit=unit.angstrom)
        ]
        self.assertListEqual(
            expected_quantities, self.monomer.ordered_positions_as_quantities
        )

    def test_core_position(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose([5.700, 3.291, 0.0], self.monomer.core_position)

    def test_centre_of_mass(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose([5.700, 3.291, 0.0], self.monomer.centre_of_mass)

    def test_geometric_centroid(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose([5.700, 3.291, 0.0], self.monomer.geometric_centroid)

    def test_translate(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        translated_monomer = self.monomer.translate(np.array([0, 0, 3.0]))
        self.assertEqual(self.translated_monomer, translated_monomer)

    def test_translate_self(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        self.monomer.translate_self(np.array([0, 0, 3.0]))
        self.assertEqual(self.translated_monomer, self.monomer)

    def test_rotate(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        rotated_monomer = self.monomer.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_monomer, rotated_monomer)

    def test_rotate_self(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        self.monomer.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_monomer, self.monomer)

    def test_create_copy(self):
        """Test expected monomer is produced.

        Returns
        -------
        None.

        """
        expected_monomer = OnebpsMonomer.from_position_array("G", [[5.7, 3.291,0]], 5,chain_id="B",bead_start_index=5)
        actual_monomer = self.monomer.create_copy(5, "B", 5)
        self.assertEqual(expected_monomer, actual_monomer)

    def test_to_pdb(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_pdb_line = (
            "ATOM      1  SG  GCU A   3       5.700   3.291   0.000  1.00  0.00"
        )
        actual_line = self.monomer.to_pdb()
        self.assertEqual(expected_pdb_line, actual_line)

    def test_to_itp(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_top_line = "1 	 SG 	 3 	 GCU 	 SG 	 1"
        actual_line = self.monomer.to_itp()
        self.assertEqual(expected_top_line, actual_line)

    def test_serialize(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_dict = {
            "beads": {0: {'name': 'SG', 'position': np.array([5.7  , 3.291, 0.   ]), 'mass': 175.116, 'charge': 0, 'id': 0, 'diameter': 0}
            },
            "chain_position": 3,
            "monomer ID": 2,
            "name": "GCU",
            "internal_bonds": None,
        }
        actual_dict = self.monomer.serialize()
        LOGGER.info(f"{actual_dict}")
        for key, value in actual_dict.items():
            if key == "beads":
                self.assertListEqual([0], list(value.keys()))
                for particle_key, particle_value in value[0].items():
                    with self.subTest(i=particle_key):
                        if particle_key == "position":
                            np.testing.assert_allclose(
                                particle_value, expected_dict[key][0][particle_key]
                            )
                        else:
                            self.assertEqual(
                                expected_dict[key][0][particle_key], particle_value
                            )
            else:
                self.assertEqual(expected_dict[key], value)