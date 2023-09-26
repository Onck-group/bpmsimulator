# -*- coding: utf-8 -*-
"""
Bond map class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
import networkx as nx
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class SaccharideDomainBondMap(DomainBondMap):
    """"""
    
    def __init__(self, adjecency_rep=None, nexclusions=2,):
        """"""
        self._bondmap = nx.Graph(adjecency_rep)
        self._updated_node_sets = False
        self._bonding_pairs = None
        self._angular_trios = None
        self._dihedral_quartets = None
        self._extended_angular_trios = None
        self._extended_dihedral_quartets = None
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
        
    
    def _populate_extended_angle_info(self, connectivity_info):
        """"""
        angular_trios = []
        angle_end_pairs = []
        LOGGER.debug("connectivity data: %s", connectivity_info)
        for connect_data in connectivity_info:
            bead1 = connect_data[0]
            for bead2, distance in connect_data[1].items():
                if distance == 3:
                    pair = [min(bead1, bead2), max(bead1, bead2)]
                    if pair not in angle_end_pairs:
                        angle_end_pairs.append(pair)
        LOGGER.debug("angle end pairs: %s", angle_end_pairs)
        for angle_end_pair in angle_end_pairs:
            path = nx.shortest_path(self.bondmap, angle_end_pair[0], angle_end_pair[1])
            path = [path[0], path[1], path[3]]
            angular_trios.append(path)
        self._extended_angular_trios = sorted(angular_trios)

    def _populate_extended_dihedral_info(self, connectivity_info):
        """"""
        dihedral_quartets = []
        dihedral_end_pairs = []
        for connect_data in connectivity_info:
            bead1 = connect_data[0]
            for bead2, distance in connect_data[1].items():
                if distance == 4:
                    pair = [min(bead1, bead2), max(bead1, bead2)]
                    if pair not in dihedral_end_pairs:
                        dihedral_end_pairs.append(pair)
        for dihedral_end_pair in dihedral_end_pairs:
            path = nx.shortest_path(
                self.bondmap, dihedral_end_pair[0], dihedral_end_pair[1]
            )
            path = [path[0], path[1], path[2], path[4]]
            dihedral_quartets.append(path)

        self._extended_dihedral_quartets = sorted(dihedral_quartets)
    
    def _populate_connectivity_info(self):
        """Populate the sets of bonds, angles and dihedrals.

        Returns
        -------
        None.

        """
        connectivity_info = nx.all_pairs_shortest_path_length(self.bondmap, cutoff=4)
        connectivity_info = [data for data in connectivity_info]
        self._populate_bond_info(connectivity_info)
        self._populate_angle_info(connectivity_info)
        self._populate_dihedral_info(connectivity_info)
        self._populate_extended_angle_info(connectivity_info)
        self._populate_extended_dihedral_info(connectivity_info)

        self._updated_node_sets = True
        self._populate_exclusions_info()
    
    def _populate_exclusions_info(self, nexclusions=2):
        """"""
        exclusion_pairs = [*self.bonding_pairs]
        if nexclusions > 1:
            exclusion_pairs += [
                [angle_trio[0], angle_trio[2]] for angle_trio in self.angular_trios
            ]
            exclusion_pairs += [
                [angle_trio[0], angle_trio[2]] for angle_trio in self.extended_angular_trios
            ]
        if nexclusions > 2:
            exclusion_pairs += [
                [dihedral_quartet[0], dihedral_quartet[3]]
                for dihedral_quartet in self.dihedral_quartets
            ]
            exclusion_pairs += [
                [dihedral_quartet[0], dihedral_quartet[3]]
                for dihedral_quartet in self.extended_dihedral_quartets
            ]

        self._exclusion_list = sorted(exclusion_pairs)
    
    @property
    def extended_angular_trios(self):
        """"""
        if self._updated_node_sets:
            return self._extended_angular_trios
        else:
            self._populate_connectivity_info()
            return self._extended_angular_trios

    @property
    def extended_dihedral_quartets(self):
        """"""
        if self._updated_node_sets:
            return self._extended_dihedral_quartets
        else:
            self._populate_connectivity_info()
            return self._extended_dihedral_quartets
    
    def create_copy(self, numbering_offset=0):
        ""
        new_bondmap = copy.deepcopy(self.bondmap)
        updated_nodelabels = {old_index: old_index+numbering_offset for old_index in self.bondmap}
        new_bondmap = nx.relabel_nodes(new_bondmap, updated_nodelabels)
        return SaccharideDomainBondMap(adjecency_rep=new_bondmap, nexclusions=self._nexclusions)