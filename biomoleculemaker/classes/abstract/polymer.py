# -*- coding: utf-8 -*-
"""
Polymer abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Polymer(ABC):
    """"""
    
    @property
    @abstractmethod
    def monomers(self):
        ""

    @property
    @abstractmethod
    def beads(self):
        ""
    
    
    @property
    @abstractmethod
    def openmm_topology_chain(self):
        ""
    

        
