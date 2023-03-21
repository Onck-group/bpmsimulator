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

    def __init__(self,bonding_pairs=None,angular_trios=None, dihedral_quartets=None,
                 bond_potentials=None,angle_potentials=None,dihedral_potentials=None):
        self.bond_potentials    =bond_potentials
        self.angle_potentials   =angle_potentials
        self.dihedral_potentials=dihedral_potentials
        self.bonding_pairs=bonding_pairs
        self.angular_trios=angular_trios
        self.dihedral_quartets=dihedral_quartets
    
    def append(self,appending_linker):
        if self.bond_potentials is None:
            self.bond_potentials=appending_linker.bond_potentials
        elif appending_linker.bond_potentials is not None:
            self.bond_potentials +=appending_linker.bond_potentials

        if self.angle_potentials is None:
            self.angle_potentials=appending_linker.angle_potentials
        elif appending_linker.angle_potentials is not None:
            self.angle_potentials +=appending_linker.angle_potentials

        if self.dihedral_potentials is None:
            self.dihedral_potentials=appending_linker.dihedral_potentials
        elif appending_linker.dihedral_potentials is not None:
            self.dihedral_potentials +=appending_linker.dihedral_potentials

        if self.bonding_pairs is None:
            self.bonding_pairs=appending_linker.bonding_pairs
        elif appending_linker.bonding_pairs is not None:
            self.bonding_pairs +=appending_linker.bonding_pairs

        if self.angular_trios is None:
            self.angular_trios=appending_linker.angular_trios
        elif appending_linker.angular_trios is not None:
            self.angular_trios +=appending_linker.angular_trios

        if self.dihedral_quartets is None:
            self.dihedral_quartets=appending_linker.dihedral_quartets
        elif appending_linker.dihedral_quartets is not None:
            self.dihedral_quartets +=appending_linker.dihedral_quartets
        
        return self
