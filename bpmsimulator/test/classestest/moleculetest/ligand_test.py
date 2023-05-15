# -*- coding: utf-8 -*-
"""
Script containing OnebpaMultiDomainProtein class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import copy
import networkx as nx
import numpy as np
from openmm import unit
from openmm.vec3 import Vec3
import openmm as mm
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.ligand import Ligand
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
from bpmsimulator.classes.molecule.threebpnnucleicacid import DEFAULT_POTENTIALS
logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class LigandTestCase(unittest.TestCase):
    """Ligand test case"""
    
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        
        self.coord_arrays = [
            np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 3.9], [4.5, 0.0, 0.0]]),
            np.array(
                [[0.0, 0.0, 1 * 7.8], [0.0, 0.0, 3.9 + 1 * 7.8], [4.5, 0.0, 1 * 7.8]]
            ),
        ]
        monomers = {
            0: ThreebpnMonomer.from_position_array("A", self.coord_arrays[2], 0),
            1: ThreebpnMonomer.from_position_array(
                "A", self.coord_arrays[1], 1, bead_start_index=3
            ),
        }
        beads = [*monomers[0].beads, *monomers[1].beads]
        self.beads = {bead.id :bead for bead in beads}
        domain_map = DomainBondMap(adjecency_rep={0: {1: {}},
        1: {2: {}, 3: {}},
        2: {},
        3: {4: {}},
        4: {5: {},},})
        
        self.potentials = DEFAULT_POTENTIALS
        self.ligand = Ligand("trial", beads=self.beads,
                             bondmap=self.bondmap,
                             potentials=self.potentials,
                             bead_type="3BPN")
    def test_(self):
        """Test expected infomration is returned.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")