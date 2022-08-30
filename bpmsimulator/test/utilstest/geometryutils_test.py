# -*- coding: utf-8 -*-
"""
Script containing geometryutils test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import math
import numpy as np
from openmm.vec3 import Vec3
import bpmsimulator.utils.geometryutils as geometryutils

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class GeometryUtilsTestCase(unittest.TestCase):
    """Test case for geometryutils."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.rot_matrix = geometryutils.generate_rotation_matrix_radians(
            np.array([1, 0, 0]), math.pi / 4
        )
        self.positions = np.array(
            [
                [-10.030764, -1.070314, -0.026721],
                [-8.202256, -1.001565, 0.035731],
                [-10.552420, 0.228376, 1.153020],
            ]
        )
        self.masses = [16, 1, 1]
        self.vec2_x = Vec3(1, 0, 0)
        self.vec2_y = Vec3(0, 1, 0)
        self.vec2_z = Vec3(0, 0, 1)

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """

    def test_calculate_geometric_centroid_vector(self):
        """Test expected array generated.

        Returns
        -------
        None.

        """
        expected_array = np.array([-9.595147, -0.614501, 0.387343])
        actual_array = geometryutils.calculate_geometric_centroid_vector(self.positions)
        np.testing.assert_allclose(actual_array, expected_array, rtol=1e-4)

    def test_calculate_mass_centroid_vector(self):
        """Test expected array generated.

        Returns
        -------
        None.

        """
        expected_array = np.array([-9.958161, -0.994345, 0.04229])
        actual_array = geometryutils.calculate_mass_centroid_vector(
            self.positions, self.masses
        )
        np.testing.assert_allclose(actual_array, expected_array, rtol=1e-4)

    def test_generate_rotation_matrix_degrees(self):
        """Test expected array generated.

        Returns
        -------
        None.

        """
        expected_array = np.array(
            [[1, 0, 0], [0.0, 0.70710678, 0.70710678], [0.0, -0.70710678, 0.70710678]]
        )
        actual_array = geometryutils.generate_rotation_matrix_degrees(
            np.array([1, 0, 0]), 45
        )
        np.testing.assert_array_almost_equal(actual_array, expected_array)

    def test_generate_rotation_matrix_radians(self):
        """Test expected array generated.

        Returns
        -------
        None.

        """
        expected_array = np.array(
            [[1, 0, 0], [0.0, 0.70710678, 0.70710678], [0.0, -0.70710678, 0.70710678]]
        )
        actual_array = self.rot_matrix
        np.testing.assert_array_almost_equal(actual_array, expected_array)

    def test_calculate_vec3_cross_product(self):
        """Test expected array generated.

        Returns
        -------
        None.

        """
        expected_vec = Vec3(0, 0, 1)
        actual_vec = geometryutils.calculate_vec3_cross_product(
            self.vec2_x, self.vec2_y
        )
        self.assertEqual(expected_vec, actual_vec)

    def test_calculate_vec3_dot_product(self):
        """Test expected array generated.

        Returns
        -------
        None.

        """

        self.assertEqual(
            1, geometryutils.calculate_vec3_dot_product(self.vec2_x, self.vec2_x)
        )
        self.assertEqual(
            0, geometryutils.calculate_vec3_dot_product(self.vec2_x, self.vec2_y)
        )

    def test_calculate_vec3_volume(self):
        """Test expected array generated.

        Returns
        -------
        None.

        """
        expected_volume = 1.0
        actual_volume = geometryutils.calculate_vec3_volume(
            self.vec2_x, self.vec2_y, self.vec2_z
        )
        self.assertAlmostEqual(expected_volume, actual_volume)
