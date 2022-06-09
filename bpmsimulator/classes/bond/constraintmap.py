"""
Constraint map class.

:Authors:
    Martijn Feenstra <>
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
        ""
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
        if not isinstance(other,ConstraintMap):
            return False
        else:
            return self.constraintmap.adj == other.constraintmap.adj
        
    @property
    def constraintmap(self):
        ""
        return self._constraintmap

    

    def add_constraint(self, bead1, bead2):
        """
        

        Parameters
        ----------
        bead1 : Bead
            Particle for bead1 .
        bead2 : Bead
            DESCRIPTION.

        Returns
        -------
        None.

        """
        distance, dist_unit = bead1.distance(bead2)
        distance_in_nanometers = distance * dist_unit.conversion_factor_to(Unit.nanometer)
        self.constraintmap.add_edge(bead1.id, bead2.id, distance=distance_in_nanometers)
        
        
    def constraint_list(self, constraint_distance, exclusions_list=None):
        ""
        # gets list of constraints to be applied.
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

        