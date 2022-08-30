# -*- coding: utf-8 -*-
"""
Script for testing molecule array generator.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import sys
import pathlib
import unittest
import bpmsimulator.generators.moleculearraygenerator as molarraygen
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


class MoleculeArrayGeneratorTestCase(unittest.TestCase):
    """Test case for molecule array generator methods."""

    def test_create_molecule_centroid_array(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """

        expected_centroid_array = np.array(
            [
                [31.0, 31.0, 31.0],
                [31.0, 31.0, 93.0],
                [31.0, 31.0, 155.0],
                [31.0, 93, 31.0],
                [31.0, 93.0, 93.0],
                [31.0, 93.0, 155.0],
                [31.0, 155.0, 31.0],
                [31.0, 155.0, 93.0],
                [31.0, 155.0, 155.0],
                [93.0, 31.0, 31.0],
                [93.0, 31.0, 93.0],
                [93.0, 31.0, 155.0],
                [93.0, 93, 31.0],
                [93.0, 93.0, 93.0],
                [93.0, 93.0, 155.0],
                [93.0, 155.0, 31.0],
                [93.0, 155.0, 93.0],
                [93.0, 155.0, 155.0],
                [155.0, 31.0, 31.0],
                [155.0, 31.0, 93.0],
                [155.0, 31.0, 155.0],
                [155.0, 93, 31.0],
                [155.0, 93.0, 93.0],
                [155.0, 93.0, 155.0],
                [155.0, 155.0, 31.0],
                [155.0, 155.0, 93.0],
                [155.0, 155.0, 155.0],
            ]
        )
        expected_box_dimensions = np.array([186.0, 186.0, 186.0])
        (
            actual_centroid_array,
            actual_box_dimensions,
        ) = molarraygen.create_molecule_centroid_array(10, 50.0, 6, "cubic")
        np.testing.assert_allclose(actual_box_dimensions, expected_box_dimensions)
        np.testing.assert_allclose(actual_centroid_array, expected_centroid_array)

    def test_create_cubic_molecule_centroid_array(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """

        expected_centroid_array = np.array(
            [
                [31.0, 31.0, 31.0],
                [31.0, 31.0, 93.0],
                [31.0, 31.0, 155.0],
                [31.0, 93, 31.0],
                [31.0, 93.0, 93.0],
                [31.0, 93.0, 155.0],
                [31.0, 155.0, 31.0],
                [31.0, 155.0, 93.0],
                [31.0, 155.0, 155.0],
                [93.0, 31.0, 31.0],
                [93.0, 31.0, 93.0],
                [93.0, 31.0, 155.0],
                [93.0, 93, 31.0],
                [93.0, 93.0, 93.0],
                [93.0, 93.0, 155.0],
                [93.0, 155.0, 31.0],
                [93.0, 155.0, 93.0],
                [93.0, 155.0, 155.0],
                [155.0, 31.0, 31.0],
                [155.0, 31.0, 93.0],
                [155.0, 31.0, 155.0],
                [155.0, 93, 31.0],
                [155.0, 93.0, 93.0],
                [155.0, 93.0, 155.0],
                [155.0, 155.0, 31.0],
                [155.0, 155.0, 93.0],
                [155.0, 155.0, 155.0],
            ]
        )
        expected_box_dimensions = np.array([186.0, 186.0, 186.0])
        (
            actual_centroid_array,
            actual_box_dimensions,
        ) = molarraygen.create_cubic_molecule_centroid_array(10, 50.0, 6)
        np.testing.assert_allclose(actual_box_dimensions, expected_box_dimensions)
        np.testing.assert_allclose(actual_centroid_array, expected_centroid_array)

    def test_create_rectangular_molecule_centroid_array(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """

        expected_centroid_array = np.array(
            [
                [31.0, 31.0, 31.0],
                [31.0, 31.0, 93.0],
                [31.0, 31.0, 155.0],
                [31.0, 93.0, 31.0],
                [31.0, 93.0, 93.0],
                [31.0, 93.0, 155.0],
                [93.0, 31.0, 31.0],
                [93.0, 31.0, 93.0],
                [93.0, 31.0, 155.0],
                [93.0, 93.0, 31.0],
                [93.0, 93.0, 93.0],
                [93.0, 93.0, 155.0],
            ]
        )
        expected_box_dimensions = np.array([124.0, 124.0, 186.0])
        (
            actual_centroid_array,
            actual_box_dimensions,
        ) = molarraygen.create_rectangular_molecule_centroid_array(10, 50.0, 6, 70.0)
        np.testing.assert_allclose(actual_box_dimensions, expected_box_dimensions)
        LOGGER.debug(f"{actual_centroid_array}")
        np.testing.assert_allclose(actual_centroid_array, expected_centroid_array)
