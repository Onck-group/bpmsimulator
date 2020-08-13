# -*- coding: utf-8 -*-
"""
Polymer abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Polymer(ABC):
    """"""
    
    def to_pdb(self):
        ""
        
    def to_top(self):
        ""
        
