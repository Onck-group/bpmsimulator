# -*- coding: utf-8 -*-
"""
Domain Bond map class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
import networkx as nx
from bpmsimulator.classes.abstract.bondmap import AbstractBondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class DomainBondMap(AbstractBondMap):
    """"""

    def __init__(self, adjecency_rep=None, nexclusions=2):
        """"""
        self._bondmap = nx.Graph(adjecency_rep)
        self._updated_node_sets = False
        self._bonding_pairs = None
        self._angular_trios = None
        self._dihedral_quartets = None
        self._exclusion_list = None
        self._nexclusions = nexclusions
        self._populate_connectivity_info()

    def __eq__(self, other):
        """Equality operator

        Parameters
        ----------
        other : object
            Object to compare to.

        Returns
        -------
        None.

        """
        if not isinstance(other, DomainBondMap):
            return False
        else:
            return self.bondmap.adj == other.bondmap.adj

    @property
    def bondmap(self):
        """"""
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
        connectivity_info = nx.all_pairs_shortest_path_length(self.bondmap, cutoff=3)
        connectivity_info = [data for data in connectivity_info]
        self._populate_bond_info(connectivity_info)
        self._populate_angle_info(connectivity_info)
        self._populate_dihedral_info(connectivity_info)

        self._updated_node_sets = True
        self._populate_exclusions_info()

    def _populate_bond_info(self, connectivity_info):
        """"""
        bonding_pairs = []
        for connect_data in connectivity_info:
            bead1 = connect_data[0]
            for bead2, distance in connect_data[1].items():
                if distance == 1:
                    pair = [min(bead1, bead2), max(bead1, bead2)]
                    if pair not in bonding_pairs:
                        bonding_pairs.append(pair)

        self._bonding_pairs = sorted(bonding_pairs)

    def _populate_angle_info(self, connectivity_info):
        """"""
        angular_trios = []
        angle_end_pairs = []
        LOGGER.debug("connectivity data: %s", connectivity_info)
        for connect_data in connectivity_info:
            bead1 = connect_data[0]
            for bead2, distance in connect_data[1].items():
                if distance == 2:
                    pair = [min(bead1, bead2), max(bead1, bead2)]
                    if pair not in angle_end_pairs:
                        angle_end_pairs.append(pair)
        LOGGER.debug("angle end pairs: %s", angle_end_pairs)
        for angle_end_pair in angle_end_pairs:
            path = nx.shortest_path(self.bondmap, angle_end_pair[0], angle_end_pair[1])
            angular_trios.append(path)
        self._angular_trios = sorted(angular_trios)

    def _populate_dihedral_info(self, connectivity_info):
        """"""
        dihedral_quartets = []
        dihedral_end_pairs = []
        for connect_data in connectivity_info:
            bead1 = connect_data[0]
            for bead2, distance in connect_data[1].items():
                if distance == 3:
                    pair = [min(bead1, bead2), max(bead1, bead2)]
                    if pair not in dihedral_end_pairs:
                        dihedral_end_pairs.append(pair)
        for dihedral_end_pair in dihedral_end_pairs:
            path = nx.shortest_path(
                self.bondmap, dihedral_end_pair[0], dihedral_end_pair[1]
            )
            dihedral_quartets.append(path)

        self._dihedral_quartets = sorted(dihedral_quartets)

    def _populate_exclusions_info(self, nexclusions=2):
        """"""
        exclusion_pairs = [*self.bonding_pairs]
        if nexclusions > 1:
            exclusion_pairs += [
                [angle_trio[0], angle_trio[2]] for angle_trio in self.angular_trios
            ]
        if nexclusions > 2:
            exclusion_pairs += [
                [dihedral_quartet[0], dihedral_quartet[3]]
                for dihedral_quartet in self.dihedral_quartets
            ]

        self._exclusion_list = sorted(exclusion_pairs)

    @property
    def bonding_pairs(self):
        """"""
        if self._updated_node_sets:
            return self._bonding_pairs
        else:
            self._populate_connectivity_info()
            return self._bonding_pairs

    @property
    def angular_trios(self):
        """"""
        if self._updated_node_sets:
            return self._angular_trios
        else:
            self._populate_connectivity_info()
            return self._angular_trios

    @property
    def dihedral_quartets(self):
        """"""
        if self._updated_node_sets:
            return self._dihedral_quartets
        else:
            self._populate_connectivity_info()
            return self._dihedral_quartets

    @property
    def exclusion_pairs(self):
        """"""
        if self._updated_node_sets:
            return self._exclusion_list
        else:
            self._populate_connectivity_info()
            return self._exclusion_list

    def create_copy(self, numbering_offset=0):
        ""
        new_bondmap = copy.deepcopy(self.bondmap)
        updated_nodelabels = {old_index: old_index+numbering_offset for old_index in self.bondmap}
        new_bondmap = nx.relabel_nodes(new_bondmap, updated_nodelabels)
        return DomainBondMap(adjecency_rep=new_bondmap, nexclusions=self._nexclusions)

    def serialize(self):
        """"""
        return nx.to_dict_of_lists(self.bondmap)
