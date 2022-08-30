# -*- coding: utf-8 -*-
"""
Script containing PeriodboundaryConditions test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
from openmm.vec3 import Vec3
from openmm import unit
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary
from bpmsimulator.classes.simulation.periodicboundaryconditions import (
    PeriodicBoundaryConditions,
    SimulationType,
)


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class PeriodicBoundaryTestCase(unittest.TestCase):
    """PeriodicBoundary Test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.example_initial_boundary = PeriodicBoundary.from_specified_distance(10.0)
        self.example_pbc = PeriodicBoundaryConditions(
            self.example_initial_boundary, SimulationType.DROPLET
        )
        self.example_slab_pbc = PeriodicBoundaryConditions(
            self.example_initial_boundary, SimulationType.SLAB
        )
        self.expected_secondary_boundary = PeriodicBoundary.from_specified_distance(
            118.41763026451811, unit=unit.nanometer
        )
        self.expected_slab_secondary_boundary = (
            PeriodicBoundary.from_specified_distances(10.0, 10.0, 100.0)
        )

    def test_periodic_boundary_condition(self):
        """Test expected infomration is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(
            self.example_initial_boundary, self.example_pbc.get_initial_pbcs()
        )
        self.assertIsNone(self.example_pbc._secondary_periodic_boundary)
        self.assertEqual(
            self.expected_secondary_boundary,
            self.example_pbc.get_secondary_pbcs(
                n_species=200, target_conc=200.0 * unit.micromolar
            ),
        )
        self.assertEqual(
            self.expected_slab_secondary_boundary,
            self.example_slab_pbc.get_secondary_pbcs(),
        )
