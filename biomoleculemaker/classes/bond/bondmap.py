# -*- coding: utf-8 -*-
"""
Bond map class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import networkx as nx

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class BondMap(object):
    """"""
    
    def __init__(self, adjecency_rep=None):
        ""
        self._bondmap = nx.DiGraph(adjecency_rep)
        self._updated_node_sets = False
        self._bonding_pairs = None
        self._angular_trios = None
        self._dihedral_quartets = None
        self._populate_connectivity_info()
        
    @property
    def bondmap(self):
        ""
        return self._bondmap
    
    
    def add_bond(self, node1, node2, **kwargs):
        """

        Parameters
        ----------
        node1 : int
            index for first node.
        node2 : int
            Index for second node.
        **kwargs : dict
            Extra descriptiors for bond.

        Returns
        -------
        None.

        """
        self.bondmap.add_edge(node1, node2, **kwargs)
        self._updated_node_sets = False
    
    def _populate_connectivity_info(self):
        """Populate the sets of bonds, angles and dihedrals.

        Returns
        -------
        None.

        """
        connectivity_info = nx.all_pairs_shortest_path_length(self.bondmap,
                                                              cutoff=3)
        self._populate_bond_info(connectivity_info)
        self._populate_angle_info(connectivity_info)
        self._populate_dihedral_info(connectivity_info)
        
    
    def _populate_bond_info(self, connectivity_info):
        ""
        bonding_pairs = set()
        for connect_data in connectivity_info:
            bead1 = connect_data[0]
            for bead2, distance in connect_data[1].items():
                if distance == 1:
                    pair = {bead1, bead2}
                    bonding_pairs.add(pair)
        
        self._bonding_pairs = bonding_pairs
        
    def _populate_angle_info(self, connectivity_info):
        ""
        angular_trios = []
        angle_ends = set()
        for connect_data in connectivity_info:
            bead1 = connect_data[0]
            for bead2, distance in connect_data[1].items():
                if distance == 1:
                    pair = {bead1, bead2}
                    angle_ends.add(pair)
        
        self._angular_trios = angular_trios
        
    def _populate_dihedral_info(self, connectivity_info):
        ""
        dihedral_quartets =[]
        dihedral_ends = set()
        for connect_data in connectivity_info:
            bead1 = connect_data[0]
            for bead2, distance in connect_data[1].items():
                if distance == 1:
                    pair = {bead1, bead2}
                    dihedral_ends.add(pair)
        
        
        self._dihedral_quartets = dihedral_quartets
        
    
    @property
    def bonding_pairs(self):
        ""
        if self._updated_node_sets:
            return self._bonding_pairs
        else:
            self._populate_connectivity_info()
            return self._bonding_pairs
        
    @property
    def angular_trios(self):
        ""
        if self._updated_node_sets:
            return self._angular_trios
        else:
            self._populate_connectivity_info()
            return self._angular_trios
        
    @property
    def dihedral_quartets(self):
        ""
        if self._updated_node_sets:
            return self._dihedral_quartets
        else:
            self._populate_connectivity_info()
            return self._dihedral_quartets
        
    