# -*- coding: utf-8 -*-
"""

Abstract base class for extended System methods.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
from abc import ABC, abstractmethod

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class ExtendedSystem(ABC):
    """Extended system abstract base class."""
    
    @abstractmethod
    def add_molecule(self, molecule):
        ""
    
    @abstractmethod
    def add_molecules(self,molecules):
        ""
    
    @abstractmethod
    def get_secondary_pbc(self,**kwargs):
        ""
        