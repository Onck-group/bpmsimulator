# -*- coding: utf-8 -*-
"""
Abstract Bond map class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class AbstractBondMap(ABC):
    """"""
    
    @property
    @abstractmethod
    def bondmap(self):
        """"""
        
    @property
    @abstractmethod
    def bonding_pairs(self):
        """"""

    @property
    @abstractmethod
    def angular_trios(self):
        """"""


    @property
    @abstractmethod
    def dihedral_quartets(self):
        """"""

    @property
    @abstractmethod
    def exclusion_pairs(self):
        """"""

    @abstractmethod
    def create_copy(self, numbering_offset=0):
        """"""