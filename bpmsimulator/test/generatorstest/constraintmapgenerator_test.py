# -*- coding: utf-8 -*-
"""
Script containing Constraintmap generator test case.

:Authors:
    Martijn Feenstra < >
"""

import logging
import unittest
import networkx as nx
from openmm import unit as Unit
import bpmsimulator.generators.constraintmapgenerator as constraintmapgenerator
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class ConstraintMapGeneratorTestCase(unittest.TestCase):
    """ConstraintMapGenerator Test Case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.bead1 = Particle("A", 0, position=[0, 0, 0], unit=Unit.nanometer)
        self.bead2 = Particle("A", 1, position=[0, 0, 1], unit=Unit.nanometer)
        self.bead3 = Particle("A", 2, position=[0, 0, 2], unit=Unit.nanometer)
        self.bead4 = Particle("A", 3, position=[0, 0, 3], unit=Unit.nanometer)
        self.bead5 = Particle("A", 4, position=[0, 1, 3], unit=Unit.nanometer)
        self.bead6 = Particle("A", 5, position=[0, 2, 3], unit=Unit.nanometer)
        self.bead_list = [
            self.bead1,
            self.bead2,
            self.bead3,
            self.bead4,
            self.bead5,
            self.bead6,
        ]

    def test_create_constraint_map(self):
        expected_map = nx.Graph(
            {
                0: {
                    1: {"distance": 1.0},
                    2: {"distance": 2.0},
                    3: {"distance": 3.0},
                    4: {"distance": 3.1622776601683795},
                    5: {"distance": 3.605551275463989},
                },
                1: {
                    0: {"distance": 1.0},
                    2: {"distance": 1.0},
                    3: {"distance": 2.0},
                    4: {"distance": 2.23606797749979},
                    5: {"distance": 2.8284271247461903},
                },
                2: {
                    0: {"distance": 2.0},
                    1: {"distance": 1.0},
                    3: {"distance": 1.0},
                    4: {"distance": 1.4142135623730951},
                    5: {"distance": 2.23606797749979},
                },
                3: {
                    0: {"distance": 3.0},
                    1: {"distance": 2.0},
                    2: {"distance": 1.0},
                    4: {"distance": 1.0},
                    5: {"distance": 2.0},
                },
                4: {
                    0: {"distance": 3.1622776601683795},
                    1: {"distance": 2.23606797749979},
                    2: {"distance": 1.4142135623730951},
                    3: {"distance": 1.0},
                    5: {"distance": 1.0},
                },
                5: {
                    0: {"distance": 3.605551275463989},
                    1: {"distance": 2.8284271247461903},
                    2: {"distance": 2.23606797749979},
                    3: {"distance": 2.0},
                    4: {"distance": 1.0},
                },
            }
        )

        actual_map = constraintmapgenerator.create_constraint_map(self.bead_list)
        LOGGER.info(actual_map.constraintmap.adj)
        self.assertEqual(expected_map.adj, actual_map.constraintmap.adj)
