# -*- coding: utf-8 -*-
"""
Monomer abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Monomer(ABC):
    """"""
    
    @property
    @abstractmethod
    def monomer_id(self):
        ""
    
    @property
    @abstractmethod
    def monomer_type(self):
        ""
    
    @property
    @abstractmethod
    def internal_bonds(self):
        ""
    
    @property
    @abstractmethod
    def beads(self):
        ""
    
    @property
    @abstractmethod
    def positions(self):
        ""
    
    @property
    @abstractmethod
    def core_position(self):
        ""
    

    @abstractmethod
    def to_pdb(self):
        ""
        
    @abstractmethod
    def to_top(self):
        ""
    @abstractmethod
    def serialize(self):
        ""