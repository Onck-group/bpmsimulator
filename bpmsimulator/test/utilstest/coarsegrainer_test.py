# -*- coding: utf-8 -*-
"""
Atomic coarse grainer test case.

:Authors:
    Martijn Feenstra <>
    Mark Driver <mdd31>
"""

import logging
import sys
import pathlib
import os
import numpy as np
import unittest
import bpmsimulator.io.atomicpdbreader as atomicpdbreader
import bpmsimulator.utils.coarsegrainer as coarsegrainer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class CoarseGrainerTestCase(unittest.TestCase):
    """test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_pdb = (
            (parent_directory / "resources/exampleatomicrna.pdb").absolute().as_posix()
        )
        self.atomic_universe = atomicpdbreader.parse_atomic_pdb_file(self.example_pdb)
        self.example_protein_pdb = (
            (parent_directory / "resources/exampleatomicproteinstructure.pdb").absolute().as_posix()
        )
        self.atomic_protein_universe = atomicpdbreader.parse_atomic_pdb_file(self.example_protein_pdb,
                                                                             molecule_type="protein")

    def test_coarse_grain_1bpa_structure(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """
        expected_coords = [
            [-7.998,  1.609, -1.49 ],
            [-4.754,  3.63 , -1.008],
            [-1.368,  3.031, -2.738],
            [ 1.663,  2.174, -0.525],
            [ 4.950,  3.274, -2.280],
            [ 6.957,  1.731,  0.626],
            [ 5.931, -1.892, -0.279],
            [ 4.569, -1.407, -3.861],
            [ 0.918, -2.504, -3.180],
            [-2.632, -1.198, -2.639],
            [-4.25,  -1.170,  0.860],
            [-7.968, -1.794,  1.715]
            ]
        actual_coords = coarsegrainer.coarse_grain_structure(self.atomic_protein_universe,
                                                             model_type="1BPA")
        LOGGER.info(f"actual coords: {actual_coords}")
        np.testing.assert_array_almost_equal(expected_coords, actual_coords)

    def test_coarse_grain_structure(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """
        expected_coords = [
            [
                np.array([12.48602738, 16.76062696, 5.14682506]),
                np.array([15.03587444, 15.52178578, 9.55433941]),
            ],
            [
                np.array([11.7638681, 20.56431742, 5.77080874]),
                np.array([10.60676114, 19.74909314, 10.05227428]),
                np.array([14.62782975, 18.50738837, 11.50799057]),
            ],
            [
                np.array([9.95426417, 23.39610581, 10.64105029]),
                np.array([11.99819324, 23.07128053, 14.90260546]),
                np.array([16.64624597, 21.12962303, 14.70974772]),
            ],
            [
                np.array([12.73038424, 26.80573367, 15.86200573]),
                np.array([16.5266682, 25.61730595, 17.98521744]),
                np.array([18.74688357, 23.96552976, 14.48049497]),
            ],
            [
                np.array([17.31672695, 29.26553857, 18.23691041]),
                np.array([21.73937428, 28.60803625, 18.32480357]),
                np.array([22.50047097, 26.29530221, 14.46188487]),
            ],
            [
                np.array([21.86515606, 32.28537438, 17.88796547]),
                np.array([26.04056933, 31.99097623, 16.21836875]),
                np.array([29.25041663, 29.33104794, 19.17914988]),
            ],
            [
                np.array([24.7200823, 30.15145756, 13.21691016]),
                np.array([28.38199935, 27.49114855, 13.49505155]),
                np.array([28.53151625, 26.07911691, 18.32520401]),
            ],
            [
                np.array([26.32869473, 25.41261964, 11.21253645]),
                np.array([28.31928273, 21.07606695, 11.56579546]),
                np.array([26.80215124, 19.56511977, 7.49608066]),
            ],
            [
                np.array([30.88420532, 21.15488214, 14.20635985]),
                np.array([27.7248324, 22.38242956, 17.12422154]),
                np.array([23.67837367, 22.95507479, 15.08166575]),
            ],
            [
                np.array([28.15878234, 18.87328404, 18.30131553]),
                np.array([24.06942297, 19.33393242, 20.3101474]),
                np.array([21.83930038, 20.33108482, 16.66573573]),
            ],
            [
                np.array([23.42804102, 15.63378034, 20.87741438]),
                np.array([18.94815972, 16.42983795, 20.85762552]),
                np.array([17.83998522, 17.73148691, 16.09769438]),
            ],
            [
                np.array([18.20051573, 12.72362341, 21.02618717]),
                np.array([14.4151835, 13.41861773, 18.5913422]),
                np.array([16.40248949, 14.74943274, 14.92883658]),
            ],
            [
                np.array([13.90181711, 9.69389387, 18.18084991]),
                np.array([11.83265265, 10.31184168, 14.16801563]),
                np.array([15.50898934, 12.08424123, 11.32613563]),
            ],
        ]

        actual_coords = coarsegrainer.coarse_grain_structure(self.atomic_universe)
        LOGGER.info(f"actual coords: {actual_coords}")
        for index, res_coords in enumerate(expected_coords):
            np.testing.assert_array_almost_equal(expected_coords[index], res_coords)

    def test_coarse_grain_residue(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """
        expected_coords = [
            [11.7638681, 20.56431742, 5.77080874],
            [10.60676114, 19.74909314, 10.05227428],
            [14.62783, 18.507388, 11.507991],
        ]
        actual_coords = coarsegrainer.coarse_grain_residue(
            self.atomic_universe.residues[1], "3BPN"
        )
        np.testing.assert_array_almost_equal(expected_coords, actual_coords)

    def test_coarse_grain_1bpa_residue(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """

        expected_coords = [-4.754,  3.63 , -1.008]
        
        actual_coords = coarsegrainer.coarse_grain_1bpa_residue(
            self.atomic_protein_universe.residues[1]
        )
        np.testing.assert_array_almost_equal(expected_coords, actual_coords)

    def test_coarse_grain_3bpn_residue(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """

        expected_coords = [
            [11.7638681, 20.56431742, 5.77080874],
            [10.60676114, 19.74909314, 10.05227428],
            [14.62783, 18.507388, 11.507991],
        ]
        actual_coords = coarsegrainer.coarse_grain_3bpn_residue(
            self.atomic_universe.residues[1]
        )
        np.testing.assert_array_almost_equal(expected_coords, actual_coords)

    def test_coarse_grain_phosphate(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """
        expected_coords = [11.7638681, 20.56431742, 5.77080874]
        actual_coords = coarsegrainer.coarse_grain_phosphate(
            self.atomic_universe.residues[1]
        )

        np.testing.assert_array_almost_equal(expected_coords, actual_coords)
        # self.assertEqual(expected_coords, actual_coords)

    def test_coarse_grain_ribose(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """
        expected_coords = [10.60676114, 19.74909314, 10.05227428]
        actual_coords = coarsegrainer.coarse_grain_ribose(
            self.atomic_universe.residues[1]
        )

        np.testing.assert_array_almost_equal(expected_coords, actual_coords)

    def test_coarse_grain_nucleotide(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """
        expected_coords = [14.62783, 18.507388, 11.507991]
        actual_coords = coarsegrainer.coarse_grain_nucleotide(
            self.atomic_universe.residues[1]
        )

        np.testing.assert_array_almost_equal(expected_coords, actual_coords)

    def test_create_atom_selection(self):
        """Test expected coordinates returned.

        Returns
        -------
        None.

        """
        expected_selection = "name C1' or name C2' or name C3' or name C4' or name C5' or name O2' or name O3' or name O4' or name O5'"
        actual_selection = coarsegrainer.create_atom_selection(
            atomicpdbreader.ATOM_GROUPS["Nribose"], 1
        )
        self.assertEqual(expected_selection, actual_selection)
