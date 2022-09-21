# -*- coding: utf-8 -*-
"""
Linker abstract class used for linking two molecules

:Authors:
    Saber Shakibi <sbr-shakibi>
"""


import logging
from abc import ABC
from typing import Protocol

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class Linker(ABC):
    """"""

    def __init__(self,bonding_pairs=None,
                 angular_trios=None,
                 dihedral_quartets=None,
                 potentials=None):
        self.poentials=potentials
        self.bonding_pairs=bonding_pairs
        self.angular_trios=angular_trios
        self.dihedral_quartets=dihedral_quartets
