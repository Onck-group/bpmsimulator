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
    
    @property
    @abstractmethod
    def position(self):
        ""
    
    @position.setter
    @abstractmethod
    def position(self, position):
        ""
    
    @property
    @abstractmethod
    def name(self):
        ""

    @name.setter
    @abstractmethod
    def name(self, name):
        ""

    @property
    @abstractmethod
    def charge(self):
        ""
        return self._charge
    @charge.setter
    @abstractmethod
    def charge(self, value):
        ""

    @abstractmethod
    def serialize(self):
        ""
    