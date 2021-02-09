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
        
    
    def test_generate_nucleic_acid_bead_chain(self):
        """Test expected coordinates are returned.

        Returns
        -------
        None.

        """
        expected_coords = [np.array([[0.0,0.0,2*7.8],
                                  [0.0,0.0, 3.9+2*7.8],
                                  [4.5,0.0,2*7.8]]),
                           np.array([[0.0,0.0,1*7.8],
                                  [0.0,0.0, 3.9+1*7.8],
                                  [4.5,0.0,1*7.8]]),
                           np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]])
                           ]
        actual_coords = coordgen.generate_nucleic_acid_bead_chain(3)
        for index, actual_coordblock in enumerate(actual_coords):
            np.testing.assert_allclose(actual_coordblock, expected_coords[index])
        
        
    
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