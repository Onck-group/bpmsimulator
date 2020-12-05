# -*- coding: utf-8 -*-
"""
Script containing SingleMoleculeSystem test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import copy
import numpy as np
from biomoleculemaker.classes.monomer.onebpamonomer import OnebpaMonomer
from biomoleculemaker.classes.bond.bondmap import BondMap
from biomoleculemaker.classes.polymer.onebpaprotein import OnebpaProtein
from biomoleculemaker.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from biomoleculemaker.classes.potential.onebpaanglepotential import OnebpaAnglePotential
from biomoleculemaker.classes.potential.onebpadihedralpotential import OnebpaDihedralPotential
from biomoleculemaker.classes.potential.onebpacoulombpotential import OnebpaCoulombPotential
from biomoleculemaker.classes.potential.onebpadispersionpotential import OnebpaDispersionPotential
import bpmparameterdata.onebpadata as onebpadata
from bpmsystemassembler.classes.periodboundary import PeriodicBoundary, Vec3
from bpmsystemassembler.classes.system.singlemoleculesystem import SingleMoleculeSystem


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class SingleMoleculeSystemTestCase(unittest.TestCase):
    """SingleMoleculeSystem Test case"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.monomers = {
                         1:OnebpaMonomer("MET", [0.0,0.0,0.0], 1, 1),
                         2:OnebpaMonomer("PHE", [3.800,0.0,0.0], 2, 2),
                         3:OnebpaMonomer("GLY", [5.700, 3.291,0.0], 3, 3),
                         4:OnebpaMonomer("LEU", [3.800, 6.582,0.0], 4, 4),
                         5:OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 5, 5),
            }
        self.bondmap = BondMap({1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {}})
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB":OnebpaCoulombPotential(150.0, 300.0),
                             "DISPERSION":OnebpaDispersionPotential()}
        self.protein = OnebpaProtein("Nup49", monomers=self.monomers, bondmap=self.bondmap,potentials=copy.deepcopy(self.potentials))
        self.periodic_boundaryconditions = PeriodicBoundary(Vec3(13, 0.0, 0.0), Vec3(0.0, 13, 0.0), Vec3(0.0, 0.0, 13))
        self.system = SingleMoleculeSystem(self.protein)
    def test_molecules(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual({"Nup49":self.protein}, self.system.molecules)
    def test_periodic_boundaryconditions(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.periodic_boundaryconditions, self.system.periodic_boundaryconditions)
    def test_forces(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.system.forces.items():
            self.assertDictEqual(self.potentials[pot_type].serialize(), potential.serialize())
    def test_positions(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_positions = {1:[0.0,0.0,0.0],
                              2:[3.800,0.0,0.0],
                              3:[5.700, 3.291,0.0],
                              4:[3.800, 6.582,0.0],
                              5:[0.0, 6.582, 0.0]}
        actual_positions = self.system.positions
        for bead_id, bead_position in actual_positions.items():
            with self.subTest(bead_id=bead_id):
                np.testing.assert_allclose(bead_position, expected_positions[bead_id])
    @unittest.skip("blank test")
    def test_(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")