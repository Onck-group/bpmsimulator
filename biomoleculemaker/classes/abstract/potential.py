# -*- coding: utf-8 -*-
"""
Potential abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Potential(ABC):
    """"""
    
    @property
    @abstractmethod
    def parameters(self):
        ""
    
    @property
    @abstractmethod
    def constants(self):
        ""
    
    @property
    @abstractmethod
    def potential_type(self):
        ""
        
    @property
    @abstractmethod
    def functional_form(self):
        ""
    
    @abstractmethod
    def to_itp(self, **particles):
        ""
        
    @abstractmethod
    def serialize(self):
        ""
        return {""}