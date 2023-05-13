# -*- coding: utf-8 -*-
"""
Script containing BondMap class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import networkx as nx
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bond.bondmap import BondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class DomainBondMapTestCase(unittest.TestCase):
    """BondMap test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.domainbondmap = DomainBondMap({1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {}})
        self.domainbondmap2 = DomainBondMap({6:{7: {}}, 7: {8: {}}, 8: {9: {}}, 9: {}})
        self.domains = {"A":self.domainbondmap, "B":self.domainbondmap2}
        self.domain_connections = {("A","B"):(5,6)}
        self.bondmap = BondMap(domainmaps=self.domains,
                               domain_connections=self.domain_connections)

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.domainbondmap
        del self.domainbondmap2
        del self.bondmap

    def test_bondmap(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_graph = nx.Graph(
            {1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {6: {}}, 6:{7: {}}, 7: {8: {}}, 8: {9: {}}, 9: {}}
        )
        self.assertEqual(expected_graph.adj, self.bondmap.bondmap.adj)

    def test_bonding_pairs(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [8, 9]]
        self.assertListEqual(expected_list, self.bondmap.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2, 3], [2, 3, 4], [3, 4, 5],
                         [4, 5, 6], [5, 6, 7],
                         [6, 7, 8], [7, 8, 9]]
        self.assertListEqual(expected_list, self.bondmap.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2, 3, 4], [2, 3, 4, 5],
                         [3, 4, 5, 6], [4, 5, 6, 7], [5, 6, 7, 8], [6, 7, 8, 9]]
        self.assertListEqual(expected_list, self.bondmap.dihedral_quartets)

    def test_exclusion_pairs(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [[1, 2], [1, 3], [2, 3], [2, 4], [3, 4], [3, 5], [4, 5],
                         [4, 6], [5, 6], [5, 7],
                         [6, 7], [6, 8], [7, 8], [7, 9], [8, 9]]
        self.assertListEqual(expected_list, self.bondmap.exclusion_pairs)

    def test_create_copy(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_graph = nx.Graph(
            {2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {6: {}}, 6: {7: {}}, 7: {8: {}}, 8: {9: {}}, 9: {10: {}}, 10: {}}
        )
        self.assertEqual(expected_graph.adj, self.bondmap.create_copy(1).bondmap.adj)