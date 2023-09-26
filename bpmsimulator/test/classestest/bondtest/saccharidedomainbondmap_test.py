# -*- coding: utf-8 -*-
"""
Script containing BondMap class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import networkx as nx
from bpmsimulator.classes.bond.saccharidedomainbondmap import SaccharideDomainBondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class SaccharideDomainBondMapTestCase(unittest.TestCase):
    """BondMap test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.bondmap = SaccharideDomainBondMap({1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {}})

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.bondmap

    def test_bondmap(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_graph = nx.Graph(
            {1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {}}
        )
        self.assertEqual(expected_graph.adj, self.bondmap.bondmap.adj)

    def test_add_bond(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        self.bondmap.add_bond(5, 6)
        expected_adjecency = {
            1: {2: {}},
            2: {1: {}, 3: {}},
            3: {2: {}, 4: {}},
            4: {3: {}, 5: {}},
            5: {4: {}, 6: {}},
            6: {5: {}},
        }
        self.assertEqual(expected_adjecency, self.bondmap.bondmap.adj)

    def test_bonding_pairs(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2], [2, 3], [3, 4], [4, 5]]
        self.assertListEqual(expected_list, self.bondmap.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2, 3], [2, 3, 4], [3, 4, 5]]
        self.assertListEqual(expected_list, self.bondmap.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2, 3, 4], [2, 3, 4, 5]]
        self.assertListEqual(expected_list, self.bondmap.dihedral_quartets)

    def test_extended_angular_trios(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2, 4], [2, 3, 5],]
        self.assertListEqual(expected_list, self.bondmap.extended_angular_trios)

    def test_extended_dihedral_quartets(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2, 3, 5], ]
        self.assertListEqual(expected_list, self.bondmap.extended_dihedral_quartets)


    def test_exclusion_pairs(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2], [1, 3], [1, 4], [2, 3], [2, 4], [2, 5], [3, 4], [3, 5], [4, 5]]
        self.assertListEqual(expected_list, self.bondmap.exclusion_pairs)

    def test_create_copy(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_graph = nx.Graph(
            {2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {6: {}}, 6: {}}
        )
        self.assertEqual(expected_graph.adj, self.bondmap.create_copy(1).bondmap.adj)