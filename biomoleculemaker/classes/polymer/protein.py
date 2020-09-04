# -*- coding: utf-8 -*-
"""
Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Protein(ABC):
    """Protein Abstract class."""
    
    @abstractmethod
    def residues(self):
        ""
    
    @abstractmethod
    def disulphide_links(self):
        ""
        
    
    