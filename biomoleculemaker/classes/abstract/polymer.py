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
    def connectivity(self):
        ""
    
    @abstractmethod
    def potentials(self):
        ""
    
    @abstractmethod
    def bonds(self):
        ""
    
    @abstractmethod
    def angles(self):
        ""
    
    @abstractmethod
    def dihedrals(self):
        ""
    
    @abstractmethod
    def potentials(self):
        ""

    @abstractmethod
    def to_pdb(self):
        ""
    
    @abstractmethod
    def to_itp(self):
        ""
        
