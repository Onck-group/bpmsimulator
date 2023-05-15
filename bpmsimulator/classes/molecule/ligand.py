# -*- coding: utf-8 -*-
"""
Ligand class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
import numpy as np
import openmm.unit as unit
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.abstract.molecule import Molecule
from bpmsimulator.classes.abstract.beadgroup import BeadGroup
from bpmsimulator.classes.abstract import gromacsapi
from bpmsimulator.classes.bond.bond import Bond


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Ligand(
        Molecule,
        BeadGroup,
        gromacsapi.GromacsMoleculeApi,
        gromacsapi.GromacsPotentialApi,
        ):
    ""
    
    def __init__(
        self,
        name,
        beads=None,
        bondmap=None,
        potentials={},
        chain_id=None,
        molecule_id=None,
        bead_type=None,
        ):
        ""
        self._name = name
        self._beads =beads
        self._bondmap = bondmap
        self._potentials = potentials
        self._bead_type = bead_type
        if chain_id is None:
            chain_id = "A"
        self._chain_id = chain_id
        if molecule_id is None:
            molecule_id = 0
        self._molecule_id = molecule_id

    