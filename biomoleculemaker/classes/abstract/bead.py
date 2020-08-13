# -*- coding: utf-8 -*-
"""
Bead abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Bead(ABC):
    """"""
    
    @abstractmethod
    def position(self):
        ""
        
    @abstractmethod
    def name(self):
        ""
    
    @abstractmethod
    def mass(self):
        ""
        
    @abstractmethod
    def serialize(self):
        ""
    