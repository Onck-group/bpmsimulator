# -*- coding: utf-8 -*-
"""
Script containing OneBPAMonomer class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from openmm import unit
from openmm.vec3 import Vec3

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBPAMonomerTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.monomer = OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 2, 3, folded=False)
        self.translated_monomer = OnebpaMonomer("GLY", [5.700, 3.291, 3.0], 2, 3)
        self.rotated_monomer = OnebpaMonomer("GLY", [-5.700, 3.291, 0.0], 2, 3)
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 1, 0]), 180
        )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.monomer
        del self.translated_monomer
        del self.rotated_monomer
        del self.rotation_matrix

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
            "OnebpaMonomer(GLY, [5.7   3.291 0.   ], 2, 3, folded=False)\n"
        )
        self.assertEqual(expected_string, repr(self.monomer))
        self.assertEqual("1bpa", self.monomer.monomer_type)
        self.assertNotEqual(None, self.monomer)

    def test_beads(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_beads = [
            Particle(
                "GLY",
                2,
                position=[5.7, 3.291, 0.0],
                mass=124,
                charge=0,
                element="G1",
                hydrophobicity=0.45,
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
        None.

        """
        expected_beads = [
            Particle(
                "GLY",
                2,
                position=[5.7, 3.291, 0.0],
                mass=124,
                charge=0,
                element="G1",
                hydrophobicity=0.45,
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
        self.assertDictEqual({2: 124}, self.monomer.masses)

    def test_ordered_masses(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        self.assertListEqual([124], self.monomer.ordered_masses)

    def test_positions(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_dict = {2: np.array([5.7, 3.291, 0.0])}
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
        expected_monomer = OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 5, 3, chain_id="B")
        actual_monomer = self.monomer.create_copy(5, "B")
        self.assertEqual(expected_monomer, actual_monomer)

    def test_to_pdb(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_pdb_line = (
            "ATOM      3  G   GLY     3       5.700   3.291   0.000  1.00  0.00"
        )
        actual_line = self.monomer.to_pdb()
        self.assertEqual(expected_pdb_line, actual_line)

    def test_to_itp(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_top_line = "3 	 G 	 3 	 GLY 	 G 	 3"
        actual_line = self.monomer.to_itp()
        self.assertEqual(expected_top_line, actual_line)

    def test_serialize(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_dict = {
            "beads": {
                2: {
                    "charge": 0,
                    "mass": 124,
                    "id": 2,
                    "name": "GLY",
                    "position": np.array([5.7, 3.291, 0.0]),
                    "diameter": 0.6,
                }
            },
            "chain_position": 3,
            "monomer ID": 2,
            "residue": "GLY",
            "internal_bonds": None,
        }
        actual_dict = self.monomer.serialize()

        for key, value in actual_dict.items():
            if key == "beads":
                self.assertListEqual([2], list(value.keys()))
                for particle_key, particle_value in value[2].items():
                    with self.subTest(i=particle_key):
                        if particle_key == "position":
                            np.testing.assert_allclose(
                                particle_value, expected_dict[key][2][particle_key]
                            )
                        else:
                            self.assertEqual(
                                expected_dict[key][2][particle_key], particle_value
                            )
            else:
                self.assertEqual(expected_dict[key], value)
