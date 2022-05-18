"""
Constraint map class.

:Authors:
    Martijn Feenstra <>
"""


import logging
import numpy as np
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
        distance = np.sqrt(np.sum((bead1.position - bead2.position)**2, axis=0))
        self.constraintmap.add_edge(bead1.id, bead2.id, distance=distance)
        
        
    def constraint_list(self, constraint_distance):
        ""
        # gets list of constraints to be applied.
        constraint_list = []
        
        for edges in self.constraintmap.edges:
            node1, node2 = edges
            distance = self.constraintmap[node1][node2]["distance"]
            if distance < constraint_distance:
                pairs = (min(node1, node2), max(node1, node2), distance)
                constraint_list.append(pairs)
        return constraint_list 

        