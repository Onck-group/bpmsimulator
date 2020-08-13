# -*- coding: utf-8 -*-
"""
Polymer abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from biomoleculemaker.classes.abstract.polymer import Polymer


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Protein(Polymer):
    """Protein class"""
    
    def __init__(self, beads=None, )