# -*- coding: utf-8 -*-
"""
Script for testing coordinate generator.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import sys
import pathlib
import unittest
import bpmsimulator.generators.coordinategenerator as coordgen
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class CoordinateGeneratorTestCase(unittest.TestCase):
    """Test case for coordinate generator methods."""
        
    @unittest.skip("Not set up method")
    def test_generate_glycosamin_bead_helix(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """
        #TODO create test of Sugar coordinate generator- a 4-6 repeat system should be sufficient.
        self.fail("not implemented")

    
    def test_generate_nucleic_acid_bead_box(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """
        expected_coords = [
            np.array([[0.0,0.0,+1.95],
                      [0.0, 0.0,-1.95],
                      [-4,-4,-1.95]]),
            np.array([[0.0,0.0,9.75],
                      [0.0, 0.0,5.85],
                      [-4,-4,5.85]]),
            np.array([[0.0,3.9,5.85],
                      [0.0, 3.9,9.75],
                      [4,-0.1,9.75]]),
            np.array([[0., 3.9, -1.95],
                      [ 0., 3.9, 1.95],
                      [ 4., -0.1, 1.95]]),
            np.array([[3.9,3.9,+1.95],
                      [3.9, 3.9,-1.95],
                      [-0.1,-0.1,-1.95]]),
            ]
        actual_coords = coordgen.generate_nucleic_acid_bead_box(5)
        for index, actual_coordblock in enumerate(actual_coords):
            np.testing.assert_allclose(actual_coordblock, expected_coords[index])
    def test_generate_nucleic_acid_bead_helix(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """
        expected_coords = [
            np.array([[-8.71,  2.14,  8.78],
                      [-5.84,  4.73,  8.69],
                      [-1.42,  1.4 ,  6.76]]),
            np.array([[-5.79,  6.85,  5.4 ],
                      [-1.95,  7.26,  5.31],
                      [-0.33,  1.97,  3.38]]),
            np.array([[-0.66,  8.95,  2.02],
                      [ 2.69,  7.02,  1.93],
                      [ 0.89,  1.79,  0.  ]]),
            ]
        actual_coords = coordgen.generate_nucleic_acid_bead_helix(3)
        for index, actual_coordblock in enumerate(actual_coords):
            np.testing.assert_allclose(actual_coordblock, expected_coords[index])
    def test_generate_nucleic_acid_bead_chain(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """
        expected_coords = [np.array([[0.0,0.0,3.9+2*7.8],
                                  [0.0,0.0, 2*7.8],
                                  [5.86,0.0,2*7.8]]),
                           np.array([[0.0,0.0,3.9+1*7.8],
                                  [0.0,0.0, 1*7.8],
                                  [5.86,0.0,1*7.8]]),
                           np.array([[0.0,0.0,3.9],
                                  [0.0,0.0, 0.0],
                                  [5.86,0.0, 0.0]])
                           ]
        actual_coords = coordgen.generate_nucleic_acid_bead_chain(3)
        for index, actual_coordblock in enumerate(actual_coords):
            np.testing.assert_allclose(actual_coordblock, expected_coords[index])
        
    def test_generate_bead_box(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.


        """
        expected_coords = [[0., 0., 0.  ],
                           [ 3.29089653,  1.9,    0.        ],
                           [ 6.58179307,  0. ,    0.        ],
                           [ 9.8726896 ,  1.9,    0.        ],
                           [ 9.8726896 ,  0. ,    3.29089653],
                           [ 9.8726896 ,  1.9,   6.58179307],
                           [ 6.58179307,  0. ,   6.58179307],
                           [ 3.29089653,  1.9,   6.58179307],
                           [ 0.,  0.  ,  6.58179307],
                           [ 0. ,  1.9 ,  9.8726896 ],
                           [ 0.,  0.  ,   13.16358614],]
        actual_coords = coordgen.generate_bead_box(11)
        LOGGER.debug("Actual coords: %s", actual_coords)
        np.testing.assert_allclose(actual_coords, expected_coords)
    
    def test_generate_bead_coil(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """
        expected_coords = [[0.0, 0.0, 0.0],
                           [3.8, 0.0, 0.0],
                           [5.7, 3.291, 0.0],
                           [3.8, 6.582, 0.0],
                           [0.0, 6.582, 0.0],
                           [-1.9, 3.291, 0.0],
                           [0.0, 0.0, 5.0],
                           [3.8, 0.0, 5.0],
                           [5.7, 3.291, 5.0],
                           [3.8, 6.582, 5.0],
                           [0.0, 6.582, 5.0]]
        actual_coords = coordgen.generate_bead_coil(11)
        np.testing.assert_allclose(actual_coords, expected_coords)

if __name__ == '__main__':
    testcase = CoordinateGeneratorTestCase()
    testcase.test_generate_nucleic_acid_bead_box()