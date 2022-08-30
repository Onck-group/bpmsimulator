# -*- coding: utf-8 -*-
"""
Script containing Particle class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
from openmm import unit
from openmm.vec3 import Vec3
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.bead.virtualsite import VirtualSite

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ParticleTestCase(unittest.TestCase):
    """Test case for Particle class methods."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.particle = VirtualSite("a1", 1, [2, 3])
        self.particle_translated = VirtualSite(
            "a1", 1, [2, 3], position=[1.0, 1.0, 2.0]
        )
        self.rotated_particle = VirtualSite("a1", 1, [2, 3], position=[1.0, -1.0, -2.0])
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([1, 0, 0]), 180
        )

    def tearDown(self):
        """Clean up after test.

        Returns
        -------
        None.

        """
        del self.particle

    def test_name(self):
        """Test expected information stored.

        Returns
        -------
        None.

        """
        self.assertEqual("a1", self.particle.name)
        self.particle.name = "a3"
        self.assertEqual("a3", self.particle.name)

    def test_properties(self):
        """Test expected properties can be set.

        Returns
        -------
        None.

        """
        self.assertAlmostEqual(0.0, self.particle.hydrophobicity)
        self.assertAlmostEqual(0.0, self.particle.charge)

    def test_position(self):
        """Test expected information stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([0.0, 0.0, 0.0])
        np.testing.assert_allclose(self.particle.position, expected_position)
        self.particle.position = np.array([1.0, 1.0, 3.0])
        np.testing.assert_allclose(self.particle.position, np.array([1.0, 1.0, 3.0]))

    def test_position_as_quantity(self):
        """Test expected Quantity is generated.

        Returns
        -------
        None.

        """
        expected_quantity = unit.Quantity(
            value=Vec3(0.0, 0.0, 0.0), unit=unit.nanometer
        )
        self.assertEqual(expected_quantity, self.particle.position_as_quantity)

    def test_create_copy(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_particle = VirtualSite("a1", 2, [3, 4])
        actual_particle = self.particle.create_copy(2, [3, 4])
        self.assertEqual(expected_particle, actual_particle)

    def test_mass(self):
        """Test expected information stored.

        Returns
        -------
        None.

        """
        expected_mass = 0
        self.assertAlmostEqual(expected_mass, self.particle.mass)
        self.particle.mass = 10.0
        self.assertAlmostEqual(10.0, self.particle.mass)

    def test_translate(self):
        """Test expected geometric operation performed.

        Returns
        -------
        None.

        """
        translated_particle = self.particle.translate(np.array([1.0, 1.0, 2.0]))
        self.assertEqual(self.particle_translated, translated_particle)

    def test_translate_self(self):
        """Test expected geometric operation performed.

        Returns
        -------
        None.

        """
        self.particle.translate_self(np.array([1.0, 1.0, 2.0]))
        self.assertEqual(self.particle_translated, self.particle)

    def test_rotate(self):
        """Test expected geometric operation performed.

        Returns
        -------
        None.

        """
        rotated_particle = self.particle_translated.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_particle, rotated_particle)

    def test_rotate_self(self):
        """Test expected geometric operation performed.

        Returns
        -------
        None.

        """
        self.particle_translated.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_particle, self.particle_translated)

    def test_serialize(self):
        """Test expected information stored.

        Returns
        -------
        None.

        """
        expected_dict = {
            "mass": 0,
            "name": "a1",
            "position": np.array([0, 0, 0]),
            "charge": 0,
            "id": 1,
            "diameter": 0.6,
        }
        actual_dict = self.particle.serialize()
        for key, value in actual_dict.items():
            if key == "position":
                np.testing.assert_allclose(value, expected_dict[key])
            else:
                self.assertEqual(expected_dict[key], value)
