# -*- coding: utf-8 -*-
"""

Abstract base class for core System methods.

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

class CoreSystem(ABC):
    """Core system abstract base class."""
    
    @property
    @abstractmethod
    def molecules(self):
        ""

    @property
    @abstractmethod
    def periodic_boundaryconditions(self):
        ""

    @property
    @abstractmethod
    def forces(self):
        ""

    @property
    @abstractmethod
    def bead_end_index(self):
        ""

    @property
    @abstractmethod
    def positions(self):
        ""

    @property
    @abstractmethod
    def ordered_positions(self):
        ""
        
    @property
    @abstractmethod
    def ordered_masses(self):
        ""
        
    @property
    @abstractmethod
    def number_of_molecules(self):
        ""
        
    @property
    @abstractmethod
    def molecule_frequency(self):
        ""
        
    @property
    @abstractmethod
    def number_of_beads(self):
        ""
        