# -*- coding: utf-8 -*-
"""
Script containing concentrationutils test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from simtk import unit
import bpmsimulator.utils.concentrationutils as concentrationutils

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class ConcentrationUtilsTestCase(unittest.TestCase):
    """Test case for concentrationutils."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
    def test_calculate_required_periodic_boundary(self):
        """Test expected values are generated.

        Returns
        -------
        None.

        """
        expected_boundary = concentrationutils.PeriodicBoundary.from_specified_distance(2.0, unit=unit.nanometer)
        actual_boundary = concentrationutils.calculate_required_periodic_boundary(8.0)
        self.assertAlmostEqual(8.0, actual_boundary.enclosed_volume())
        self.assertEqual(expected_boundary, actual_boundary)
    @unittest.skip("Logic still to complete")
    def test_calculate_required_volume(self):
        """Test expected values are generated.

        Returns
        -------
        None.

        """
        concentration = 200.0 * unit.micromolar
        self.assertEqual(1.0* unit.nanometer**3/unit.mole, concentrationutils.calculate_required_volume(concentration, 200.0))
        