# -*- coding: utf-8 -*-
"""
Coarse grain molecule builder test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import sys
import pathlib
import os
import numpy as np
import pandas
import unittest
from unittest.mock import patch, mock_open
from bpmsimulator.cgbuilder import moleculebuilder
from bpmsimulator.utils import geometryutils

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class MoleculeBuilderTestCase(unittest.TestCase):
    """Test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]

        self.example_coordinates = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [-1.0, 0.0, 0.0],
                [0.0, -1.0, 0.0],
            ]
        )
        self.example_coordinates_translated = np.array(
            [
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
                [-1.0, 0.0, 1.0],
                [0.0, -1.0, 1.0],
            ]
        )
        self.rotated_coordinates = np.array(
            [
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [-1.0, 0, 0.0],
                [0.0, -1.0, 0.0],
                [1.0, 0.0, 0.0],
            ]
        )
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0.0, 0.0, 1.0]), -90
        )
        self.protein_data = pandas.DataFrame(
            data={
                "ResID": [1, 2, 3, 4, 5],
                "Resname": ["PHE", "MET", "ALA", "GLY", "GLY"],
                "chainID": [
                    "A",
                    "A",
                    "A",
                    "A",
                    "A",
                ],
                "Position": [row for row in self.example_coordinates],
                "Folded": [
                    True,
                    True,
                    True,
                    True,
                    True,
                ],
            }
        )
        self.expected_pdbcontents = """TITLE     CHAIN
MODEL        1
ATOM      1  FF  PHE A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2  FM  MET A   2       1.000   0.000   0.000  1.00  0.00
ATOM      3  FA  ALA A   3       0.000   1.000   0.000  1.00  0.00
ATOM      4  FG  GLY A   4      -1.000   0.000   0.000  1.00  0.00
ATOM      5  FG  GLY A   5       0.000  -1.000   0.000  1.00  0.00

TER
ENDMDL
"""
        self.example_protein_pdb = (
            (parent_directory / "resources/exampleatomicproteinstructure.pdb")
            .absolute()
            .as_posix()
        )

    def test_extract_folded_domain_data(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        expected_data = pandas.DataFrame(
            data={
                "Resname": {1: "LYS", 2: "THR", 3: "TRP", 4: "ASN", 5: "PRO"},
                "ResID": {1: 1, 2: 2, 3: 3, 4: 4, 5: 5},
                "Position": {
                    1: np.array([-7.99800014, 1.60899997, -1.49000001]),
                    2: np.array([-4.75400019, 3.63000011, -1.00800002]),
                    3: np.array([-1.36800003, 3.0309999, -2.73799992]),
                    4: np.array([1.66299999, 2.17400002, -0.52499998]),
                    5: np.array([4.94999981, 3.27399993, -2.27999997]),
                },
                "Folded": {1: True, 2: True, 3: True, 4: True, 5: True},
            },
            
        )

        actual_data = moleculebuilder.extract_folded_domain_data(
            self.example_protein_pdb, (1, 5)
        )
        LOGGER.info(f"{actual_data.to_dict()}")
        pandas.testing.assert_frame_equal(expected_data, actual_data)

    def test_domain_com(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose(
            np.array([0.0, 0.0, 0.0]),
            moleculebuilder.domain_com(self.example_coordinates),
        )

    def test_growth_direction(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        growth_direction = moleculebuilder.growth_direction(
            np.array([0.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0])
        )
        np.testing.assert_allclose(np.array([1.0, 0.0, 0.0]), growth_direction)

    def test_create_idr_chain_pos(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        chain_pos = moleculebuilder.create_idr_chain_pos(
            np.array([0.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]), 2
        )
        expected_arrays = [
            np.array([1.949359, 0.0, 0.0]),
            np.array([1.949359 * 2, 0.0, 0.0]),
            np.array([1.949359 * 3, 0.0, 0.0]),
        ]
        np.testing.assert_allclose(expected_arrays, chain_pos)

    def test_get_domain_vector(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        actual_vector = moleculebuilder.get_domain_vector(
            np.array([0.0, 0.0, 0.0]), np.array([0.0, -1.0, 0.0])
        )
        np.testing.assert_allclose(np.array([0.0, -1.0, 0.0]), actual_vector)

    def test_get_domain_rotation_angle(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        expected_angle = np.pi / 2.0
        actual_angle = moleculebuilder.get_domain_rotation_angle(
            np.array([1.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0])
        )
        self.assertAlmostEqual(expected_angle, actual_angle)

    def test_translate_domain(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        translatedcoords = moleculebuilder.translate_domain(
            np.array([0.0, 0.0, 1.0]), self.example_coordinates, (0, 5)
        )
        np.testing.assert_allclose(
            self.example_coordinates_translated, translatedcoords
        )

    def test_rotate_domain(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        rotated_coords = moleculebuilder.rotate_domain(
            self.rotation_matrix, self.example_coordinates, (0, 5)
        )
        np.testing.assert_allclose(self.rotated_coordinates, rotated_coords, atol=10e-4)

    @patch("bpmsimulator.cgbuilder.moleculebuilder.open", new_callable=mock_open)
    def test_write_pdb(self, openmock):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """

        moleculebuilder.write_pdb(self.protein_data, "test.pdb")

        openmock().write.assert_any_call(self.expected_pdbcontents)

    def test_convert_to_pdb(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        expected_contents = """ATOM      1  FF  PHE A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2  FM  MET A   2       1.000   0.000   0.000  1.00  0.00
ATOM      3  FA  ALA A   3       0.000   1.000   0.000  1.00  0.00
ATOM      4  FG  GLY A   4      -1.000   0.000   0.000  1.00  0.00
ATOM      5  FG  GLY A   5       0.000  -1.000   0.000  1.00  0.00

TER
"""
        self.assertMultiLineEqual(
            expected_contents, moleculebuilder.convert_to_pdb(self.protein_data)
        )

    def test_convert_row_to_pdb(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        expected_line = (
            "ATOM      1  FF  PHE A   1       0.000   0.000   0.000  1.00  0.00"
        )
        self.assertEqual(
            expected_line, moleculebuilder.convert_row_to_pdb(self.protein_data.loc[0])
        )

    def test_get_atom_name(self):
        """Test that expected information is returned.

        Returns
        -------
        None.

        """
        LOGGER.info(f"{self.protein_data.loc[0]}")
        self.assertEqual("FF", moleculebuilder.get_atom_name(self.protein_data.loc[0]))
