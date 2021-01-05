# -*- coding: utf-8 -*-
"""
Script containing MultiMoleculeSystem test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import copy
import numpy as np
from simtk.unit import Quantity, nanometer
from simtk import unit
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.polymer.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpadispersionpotential import OnebpaDispersionPotential
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.periodboundary import PeriodicBoundary, Vec3
from bpmsimulator.classes.system.multimoleculesystem import MultiMoleculeSystem

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class MultiMoleculeSystemTestCase(unittest.TestCase):
    """SingleMoleculeSystem Test case"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.monomers = {
                         0:OnebpaMonomer("MET", [0.0,0.0,0.0], 0, 1),
                         1:OnebpaMonomer("PHE", [3.800,0.0,0.0], 1, 2),
                         2:OnebpaMonomer("GLY", [5.700, 3.291,0.0], 2, 3),
                         3:OnebpaMonomer("LEU", [3.800, 6.582,0.0], 3, 4),
                         4:OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 4, 5),
            }
        self.bondmap = BondMap({0: {1: {}}, 1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {}})
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB":OnebpaCoulombPotential(150.0, 300.0),
                             "DISPERSION":OnebpaDispersionPotential()}
        self.protein = OnebpaProtein("Nup49", monomers=self.monomers, bondmap=self.bondmap,potentials=copy.deepcopy(self.potentials))
        translated_protein = self.protein.translate([0.0,0.0,10.0])
        
        self.protein2 = translated_protein.create_copy(id_start=5,molecule_id=1)
        LOGGER.info("Protein2 Molecule ID: %d", self.protein2.molecule_id)
        self.periodic_boundaryconditions = PeriodicBoundary(Vec3(11.0, 0.0, 0.0),
                                                            Vec3(0.0, 11.0, 0.0),
                                                            Vec3(0.0, 0.0, 11.0), unit=unit.nanometer)
        
        self.system = MultiMoleculeSystem(potentials=self.potentials, molecules=[self.protein, self.protein2])
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.system
    def test_molecules(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(2, len(self.system.molecules))
    def test_add_molecules(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(2, len(self.system.molecules))
    def test_add_molecule(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(2, len(self.system.molecules))
    def test_periodic_boundaryconditions(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(self.periodic_boundaryconditions, self.system.periodic_boundaryconditions)
    @unittest.skip("Not ready to implement")
    def test_forces(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("Not ready to implement")
    def test_positions(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("Not ready to implement")
    def test_ordered_positions(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("Not ready to implement")
    def test_topology(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("Not ready to implement")
    def test_openmmsystem(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
        