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
from bpmsimulator.classes.molecule.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential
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
    def test_forces(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.system.forces.items():
            self.assertDictEqual(self.potentials[pot_type].serialize(), potential.serialize())
    def test_bead_end_index(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(9, self.system.bead_end_index)
    def test_positions(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        
        expected_positions = {0:[0.0,0.0,0.0],
                              1:[3.800,0.0,0.0],
                              2:[5.700, 3.291,0.0],
                              3:[3.800, 6.582,0.0],
                              4:[0.0, 6.582, 0.0],
                              5:[0.0,0.0,10.0],
                              6:[3.800,0.0,10.0],
                              7:[5.700, 3.291,10.0],
                              8:[3.800, 6.582,10.0],
                              9:[0.0, 6.582, 10.0]}
        actual_positions = self.system.positions
        LOGGER.info("Positions: %s", actual_positions)
        for bead_id, bead_position in actual_positions.items():
            with self.subTest(bead_id=bead_id):
                np.testing.assert_allclose(bead_position, expected_positions[bead_id])
    def test_ordered_positions(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        expected_positions = [unit.Quantity(value=Vec3(x=0.0, y=0.0, z=0.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.38, y=0.0, z=0.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.5700000000000001, y=0.3291, z=0.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.38, y=0.6582, z=0.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.0, y=0.6582, z=0.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.0, y=0.0, z=1.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.38, y=0.0, z=1.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.5700000000000001, y=0.3291, z=1.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.38, y=0.6582, z=1.0), unit=unit.nanometer),
                              unit.Quantity(value=Vec3(x=0.0, y=0.6582, z=1.0), unit=unit.nanometer)]
        actual_positions = self.system.ordered_positions
        self.assertListEqual(actual_positions, expected_positions)
    def test_topology(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_topology = self.system.topology
        self.assertEqual(10, len(list(actual_topology.residues())))
        self.assertEqual(10, len(list(actual_topology.atoms())))
        self.assertEqual(2, len(list(actual_topology.chains())))
        self.assertEqual(8, len(list(actual_topology.bonds())))
    def test_openmmsystem(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        openmm_system = self.system.openmmsystem
        self.assertEqual(10, openmm_system.getNumParticles())
        self.assertEqual(5, openmm_system.getNumForces())
        expected_box_vectors = [Quantity(value=Vec3(x=11.0, y=0.0, z=0.0), unit=nanometer),
                                Quantity(value=Vec3(x=0.0, y=11.0, z=0.0), unit=nanometer),
                                Quantity(value=Vec3(x=0.0, y=0.0, z=11.0), unit=nanometer)]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
        