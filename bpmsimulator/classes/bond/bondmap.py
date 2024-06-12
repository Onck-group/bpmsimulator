# -*- coding: utf-8 -*-
"""
Bond map class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import networkx as nx
from bpmsimulator.classes.abstract.bondmap import AbstractBondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class BondMap(AbstractBondMap):
    """"""

    def __init__(self, adjecency_rep=None, domainmaps=None, domain_connections=None,
                 inter_domain_constraints=None,
                 ignore_angles=[],
                 ignore_dihedrals=[],
                 stacking_interactions=[],
                 nexclusions=2):
        """"""
        self._domainmaps = domainmaps
        self._domain_connections = domain_connections
        self._inter_domain_constraints = inter_domain_constraints
        self._ignore_angles = ignore_angles
        self._ignore_dihedrals = ignore_dihedrals
        self._stacking_interactions = stacking_interactions
        if adjecency_rep is not None:
            self._bondmap = nx.Graph(adjecency_rep)
        else:
            self._bondmap = self._create_full_bond_map(self._domainmaps, self._domain_connections)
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
        if not isinstance(other, BondMap):
            return False
        else:
            return self.bondmap.adj == other.bondmap.adj
        
    def _create_full_bond_map(self, domainmaps, domain_connections):
        ""
        bondmap = nx.compose_all([domainmap.bondmap for domainmap in self._domainmaps.values()])
        for domain_name, domain_connection in domain_connections.items():
            bondmap.add_edge(domain_connection[0], domain_connection[1])
        
        return bondmap
    
    @property
    def bondmap(self):
        """"""
        return self._bondmap
    
    @property
    def domain_maps(self):
        ""
        return self._domainmaps

    def _populate_connectivity_info(self):
        """Populate the sets of bonds, angles and dihedrals.

        Returns
        -------
        None.

        """
        
        
        self._populate_bond_info()
        self._populate_angle_info()
        self._populate_dihedral_info()

        self._updated_node_sets = True
        self._populate_exclusions_info()
        
    def _populate_bond_info(self):
        """"""
        bonding_pairs = []
        for domain_name, domainmap in self.domain_maps.items():
            bonding_pairs.extend(domainmap.bonding_pairs)
        inter_domain_bonds = {}
        for domain_names, domain_connection in self._domain_connections.items():
            bonding_pairs.append([min(domain_connection), max(domain_connection)])
            inter_domain_bonds[domain_names] = [min(domain_connection), max(domain_connection)]
        self._bonding_pairs = sorted(bonding_pairs)
        self._inter_domain_bonds = inter_domain_bonds
        
    def _populate_angle_info(self):
        """"""
        angular_trios = []
        for domain_name, domainmap in self.domain_maps.items():
            if domain_name not in self._ignore_angles:
                angular_trios.extend(domainmap.angular_trios)
        
        inter_domain_angles = {}
        for domain_names, domain_connection in self._domain_connections.items():
            ego_graph1 = nx.ego_graph(self.bondmap, domain_connection[0], radius=1)
            ego_graph2 = nx.ego_graph(self.bondmap, domain_connection[1], radius=1)
            domain_interface = nx.compose(ego_graph1, ego_graph2)
            connectivity_info = nx.all_pairs_shortest_path_length(domain_interface, cutoff=2)
            angle_data = self._domain_connection_angle_info(connectivity_info)
            angular_trios.extend(angle_data)
            inter_domain_angles[domain_names] = angle_data
        self._angular_trios = sorted(angular_trios)
        self._inter_domain_angles = inter_domain_angles

    def _domain_connection_angle_info(self, connectivity_info):
        ""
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
        return angular_trios

    def _populate_dihedral_info(self):
        """"""
        dihedral_quartets = []
        for domain_name, domainmap in self.domain_maps.items():
            if domain_name not in self._ignore_dihedrals:
                dihedral_quartets.extend(domainmap.dihedral_quartets)
        
        inter_domain_dihedrals = {}
        for domain_names, domain_connection in self._domain_connections.items():
            ego_graph1 = nx.ego_graph(self.bondmap, domain_connection[0], radius=2)
            ego_graph2 = nx.ego_graph(self.bondmap, domain_connection[1], radius=2)
            domain_interface = nx.compose(ego_graph1, ego_graph2)
            connectivity_info = nx.all_pairs_shortest_path_length(domain_interface, cutoff=3)
            dihedral_data = self._domain_connection_dihedral_info(connectivity_info, domain_connection)
            dihedral_quartets.extend(dihedral_data)
            inter_domain_dihedrals[domain_names] = dihedral_data
        self._dihedral_quartets = sorted(dihedral_quartets)
        self._inter_domain_dihedrals = inter_domain_dihedrals
        
    def _domain_connection_dihedral_info(self, connectivity_info, domain_connection):
        ""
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
            if all(x in path for x in domain_connection):
                dihedral_quartets.append(path)
        return dihedral_quartets
    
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

    @property
    def inter_domain_constraints(self):
        if self._inter_domain_constraints is not None:
            return self._inter_domain_constraints
        else:
            return []

    def create_copy(self, numbering_offset=0):
        """"""
        new_domainmaps = {domain_name:domainmap.create_copy(numbering_offset) for domain_name,domainmap in self.domain_maps.items()}
        new_domain_connections = {domain_names:[index +numbering_offset for index in domain_connection] for domain_names, domain_connection in self._domain_connections.items()}
        return BondMap(domainmaps=new_domainmaps,
            domain_connections=new_domain_connections,
            inter_domain_constraints=self._inter_domain_constraints,
                         ignore_angles=self._ignore_angles,
                         ignore_dihedrals=self._ignore_dihedrals,
                         stacking_interactions=self._stacking_interactions,
                         nexclusions=self._nexclusions
            )

    def serialize(self):
        """"""
        return nx.to_dict_of_lists(self.bondmap)