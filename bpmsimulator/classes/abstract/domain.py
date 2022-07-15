# -*- coding: utf-8 -*-
"""
Domain abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod
from typing import Protocol

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Domain(ABC):
    """"""
    
    
    @property
    @abstractmethod
    def domain_id(self):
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

    