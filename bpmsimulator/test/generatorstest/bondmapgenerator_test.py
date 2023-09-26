# -*- coding: utf-8 -*-
"""
Script containing Bondmap generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import networkx as nx
import bpmsimulator.generators.bondmapgenerator as bondmapgenerator


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class BondMapGeneratorTestCase(unittest.TestCase):
    """BondMapGenerator Test Case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None

    def test_generate_threespn_na_bondmap(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_map = nx.Graph(
            {
                0: {1: {}},
                1: {2: {}, 3: {}},
                2: {},
                3: {4: {}},
                4: {5: {}, 6: {}},
                5: {},
                6: {7: {}},
                7: {8: {}},
                8: {},
            }
        )
        actual_map = bondmapgenerator.generate_threespn_na_bondmap(3)
        LOGGER.info(actual_map.bondmap.adj)
        self.assertEqual(expected_map.adj, actual_map.bondmap.adj)

    def test_generate_threespn_na_bondmap_ribose_start(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_map = nx.Graph(
            {
                0: {1: {}, 2: {}},
                1: {0: {}},
                2: {0: {}, 3: {}},
                3: {2: {}, 4: {}, 5: {}},
                4: {3: {}},
                5: {3: {}, 6: {}},
                6: {5: {}, 7: {}},
                7: {6: {}},
            }
        )
        actual_map = bondmapgenerator.generate_threespn_na_bondmap(
            3, phosphate_start=False
        )
        LOGGER.info(actual_map.bondmap.adj)
        self.assertEqual(expected_map.adj, actual_map.bondmap.adj)

    def test_generate_onebpa_protein_bondmap(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_map = nx.Graph({0: {1: {}}, 1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {}})
        actual_map = bondmapgenerator.generate_onebpa_protein_bondmap(5)
        LOGGER.info(actual_map.bondmap.adj)
        self.assertEqual(expected_map.adj, actual_map.bondmap.adj)
        
    def test_generate_1bps_bondmap(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_map = nx.Graph({0: {2: {}}, 2: {4: {}}, 4: {6: {}}, 6: {8: {}}, 8: {}})
        actual_map = bondmapgenerator.generate_1bps_bondmap(5)
        LOGGER.info(actual_map.bondmap.adj)
        self.assertEqual(expected_map.adj, actual_map.bondmap.adj)