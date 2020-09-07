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
    def bondmap(self):
        ""
    
    @property
    @abstractmethod
    def potentials(self):
        ""
    
    @property
    @abstractmethod
    def bonding_pairs(self):
        ""
    
    @abstractmethod
    def angular_trios(self):
        ""
    
    @abstractmethod
    def dihedral_quartets(self):
        ""
    
    @abstractmethod
    def to_pdb(self):
        ""
    
    @abstractmethod
    def to_itp(self, **kwargs):
        ""
    
    @abstractmethod
    def to_ndx(self, **kwargs):
        ""
        
    
    @abstractmethod
    def serialize(self, **kwargs):
        ""
        
