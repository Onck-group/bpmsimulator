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
    
    @abstractmethod
    def monomer_id(self):
        ""
    
    @abstractmethod
    def monomer_type(self):
        ""
    @abstractmethod
    def beads(self):
        ""
    
    @abstractmethod
    def positions(self):
        ""
    
    @abstractmethod
    def core_position(self):
        ""
    
    @abstractmethod
    def to_pdb(self):
        ""
        
    @abstractmethod
    def to_top(self):
        ""