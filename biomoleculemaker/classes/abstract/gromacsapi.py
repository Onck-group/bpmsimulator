# -*- coding: utf-8 -*-
"""
GROMACS API abstract classes.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class GromacsPotentialApi(ABC):
    """GROMACS Potential API Abstract class."""
    
    
    @abstractmethod
    def to_itp(self, **particles):
        ""
    
class GromacsMoleculeApi(ABC):
    """GROMACS Molecule API Abstract class."""
    
    
    @abstractmethod
    def to_ndx(self, **kwargs):
        ""