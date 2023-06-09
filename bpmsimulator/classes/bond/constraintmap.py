"""
Constraint map class.

:Authors:
    Martijn Feenstra <>
    Saber Shakibi <sbr-shakibi>
"""


import logging
import numpy as np
from openmm import unit as Unit
import networkx as nx

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ConstraintMap(object):
    """"""

    def __init__(self, adjecency_rep=None):
        """"""
        self._constraintmap = nx.Graph(adjecency_rep)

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
        if not isinstance(other, ConstraintMap):
            return False
        else:
            return self.constraintmap.adj == other.constraintmap.adj

    @property
    def constraintmap(self):
        """"""
        return self._constraintmap

    def add_constraint(self, bead1, bead2, max_distance=np.inf):
        """


        Parameters
        ----------
        bead1 : Bead
            Particle for bead1 .
        bead2 : Bead
            DESCRIPTION.
        max_distance : FLOAT
            Maximum distance between two beads in nm.

        Returns
        -------
        None.

        """
        distance, dist_unit = bead1.distance(bead2)
        distance_in_nanometers = distance * dist_unit.conversion_factor_to(
            Unit.nanometer
        )
        # Adding position data to each node in the graph
        self.constraintmap.add_node(bead1.id, position=bead1.position)
        self.constraintmap.add_node(bead2.id, position=bead2.position)
        # Adding distance data to the edges of the graph
        if distance_in_nanometers < max_distance:
            self.constraintmap.add_edge(bead1.id, bead2.id, distance=distance_in_nanometers)

    def constraint_list_by_maxconstraints(self, exclusions_list=None,max_constraint_no=5):
        """"""
        # gets list of constraints to be applied.
        constraint_list = []
        node_count=len(self.constraintmap.nodes)
        constraint_no = np.zeros((node_count,1))
        
        
        for node in self.constraintmap.nodes:
            if len(self.constraintmap[node]) > max_constraint_no:
                node_adjacency_no=len(self.constraintmap[node])
                # Finding the least colinear bonds for an improved stability of the structure
                colinearity_list=np.zeros((round(node_adjacency_no * (node_adjacency_no-1)/2),3))
                node_adjacency_list=[node_i for node_i in self.constraintmap[node].keys()]
                k=0
                for i, node_i in enumerate(node_adjacency_list):
                    for j in range(i+1,len(node_adjacency_list)):
                        colinearity_list[k,0]=node_i
                        colinearity_list[k,1]=node_adjacency_list[j]
                        node_nodei_vec=self.constraintmap.nodes[node_i]["position"]-self.constraintmap.nodes[node]["position"]
                        node_nodej_vec=self.constraintmap.nodes[node_adjacency_list[j]]["position"]-self.constraintmap.nodes[node]["position"]
                        cross_product=np.cross(node_nodei_vec,node_nodej_vec)
                        # Essentially getting sine of angle between two bonds
                        colinearity_list[k,2]=np.sqrt(cross_product.dot(cross_product))/np.sqrt(node_nodej_vec.dot(node_nodej_vec))/np.sqrt(node_nodei_vec.dot(node_nodei_vec))
                        k +=1
                # Sorting to get the least sine of angles => least colinear bonds
                colinearity_list=colinearity_list[colinearity_list[:, 2].argsort()]
                node_i = int(colinearity_list[-1,0])
                node_j = int(colinearity_list[-1,1])
                
                # Finding the least coplanar bonds for an improved stability of the structure
                coplanarity_list=np.zeros((node_adjacency_no-2,2))
                reduced_adjacency_list = [node_k for node_k in node_adjacency_list if (node_k != node_i and node_k != node_j)]
                node_nodei_vec=self.constraintmap.nodes[node_i]["position"]-self.constraintmap.nodes[node]["position"]
                node_nodej_vec=self.constraintmap.nodes[node_j]["position"]-self.constraintmap.nodes[node]["position"]
                cross_product = np.cross(node_nodei_vec,node_nodej_vec)
                cross_product = cross_product / np.sqrt(cross_product.dot(cross_product))
                for k, node_k in enumerate(reduced_adjacency_list):
                    coplanarity_list[k,0]=node_k
                    node_nodek_vec=self.constraintmap.nodes[reduced_adjacency_list[k]]["position"]-self.constraintmap.nodes[node]["position"]
                    # Essentially getting |cosine| of the angle to node_k with respect to plane of the two previous bonds.
                    coplanarity_list[k,1]=abs(np.dot(cross_product,node_nodek_vec))/np.sqrt(node_nodek_vec.dot(node_nodek_vec))
                # Sorting to get the least cosine of angles => least coplanar bonds
                coplanarity_list=coplanarity_list[coplanarity_list[:, 1].argsort()]
                # Removing the least coplanar bonds from the end of the coplanatiry list
                for i in range(0, node_adjacency_no- max_constraint_no):
                    self.constraintmap.remove_edge(node,coplanarity_list[-i-1,0])
                    
        # Writing the list of constraints
        for edges in self.constraintmap.edges:
            node1, node2 = edges
            index_pair = [min(node1, node2), max(node1, node2)]
            if exclusions_list is not None:
                if index_pair in exclusions_list:
                    continue
            distance = self.constraintmap[node1][node2]["distance"]
            pairs = (*index_pair, distance)
            constraint_list.append(pairs)
        return constraint_list
    
    def constraint_list_by_distance(self, constraint_distance, exclusions_list=None):
        """"""
        # gets list of constraints to be applied, using a simple distance cutoff.
        constraint_list = []

        for edges in self.constraintmap.edges:
            node1, node2 = edges
            index_pair = [min(node1, node2), max(node1, node2)]
            if exclusions_list is not None:
                if index_pair in exclusions_list:
                    continue
            distance = self.constraintmap[node1][node2]["distance"]

            if distance < constraint_distance:
                pairs = (*index_pair, distance)
                constraint_list.append(pairs)
        return constraint_list
