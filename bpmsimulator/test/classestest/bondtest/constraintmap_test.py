"""
Script containing ConstraintMap class test case.

:Authors:
    Martijn Feenstra < >
"""

import logging
import unittest
import pathlib
from openmm import unit as Unit
import networkx as nx
import bpmsimulator.generators.constraintmapgenerator as constraintmapgenerator
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.bond.constraintmap import ConstraintMap
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class ConstraintMapTestCase(unittest.TestCase):
    """ConstraintMap test case."""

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
        self.bead7 = Particle("A", 6, position=[0, 2, 4], unit=Unit.nanometer)
        self.bead8 = Particle("A", 7, position=[0, 2, 5], unit=Unit.nanometer)
        self.bead_list = [
            self.bead1,
            self.bead2,
            self.bead3,
            self.bead4,
            self.bead5,
            self.bead6,
        ]
        self.constraintmap = constraintmapgenerator.create_constraint_map(
            self.bead_list
        )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.constraintmap

    def test_constraintmap(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_graph = nx.Graph(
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
        self.assertEqual(expected_graph.adj, self.constraintmap.constraintmap.adj)

    def test_add_constraint(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """

        self.constraintmap.add_constraint(self.bead7, self.bead8)
        expected_graph = nx.Graph(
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
                6: {7: {"distance": 1.0}},
                7: {6: {"distance": 1.0}},
            }
        )
        self.assertEqual(expected_graph.adj, self.constraintmap.constraintmap.adj)
    
    def test_constraint_list_by_maxconstraints(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        expected_information = [
            (0, 5, 3.605551275463989), 
            (2, 3, 1.0),
            (4, 5, 1.0)
        ]
        actual_constraints = self.constraintmap.constraint_list_by_maxconstraints([[0, 1]], max_constraint_no=2)
        self.assertListEqual(expected_information, actual_constraints)
    
    def test_constraint_list_by_distance(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        expected_information = [
            (1, 2, 1.0),
            (2, 3, 1.0),
            (3, 4, 1.0),
            (4, 5, 1.0),
        ]
        actual_constraints = self.constraintmap.constraint_list_by_distance(1.1, [[0, 1]])
        self.assertListEqual(expected_information, actual_constraints)
