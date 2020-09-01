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
    
    @abstractmethod
    def parameters(self):
        ""
    
    @abstractmethod
    def constants(self):
        ""
    
    @abstractmethod
    def functional_form(self):
        ""
    
    @abstractmethod
    def to_top(self):
        ""