# -*- coding: utf-8 -*-
"""
Script containing ThreeSPNDihedralPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
from openmm import unit
from openmm.unit.quantity import Quantity
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import ThreeSPNDihedralPotential
import bpmsimulator.information.threespndata as threespndata
from bpmsimulator.classes.bead.particle import Particle
import openmm as mm

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreeSPNAnglePotentialTestCase(unittest.TestCase):
    """Test case for ThreeSPNBondedPotential."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.potential = ThreeSPNDihedralPotential()
        self.particle_positions = np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]])
        self.phosphase_particle = Particle("P", bead_id=0, position=self.particle_positions[0],
                                  mass=threespndata.BEAD_MASSES["P"],
                                  charge=threespndata.BEAD_CHARGES["P"],
                                  diameter=threespndata.BEAD_DIAMETERS["P"],
                                  element="PN1",
                                  hydrophobicity=0.0)
        self.sugar_particle = Particle("S", 1,  position=self.particle_positions[1],
                                  mass=threespndata.BEAD_MASSES["S"],
                                  charge=threespndata.BEAD_CHARGES["S"],
                                  diameter=threespndata.BEAD_DIAMETERS["S"],
                                  element="SD1",
                                  hydrophobicity=0)
        self.base_particle = Particle("A", 2, position=self.particle_positions[2],
                                  mass=threespndata.BEAD_MASSES["A"],
                                  charge=threespndata.BEAD_CHARGES["A"],
                                  diameter=threespndata.BEAD_DIAMETERS["A"],
                                  element="AN1",
                                  hydrophobicity=0)
        self.phosphase_particle2 = Particle("P", bead_id=3, position=self.particle_positions[0],
                                  mass=threespndata.BEAD_MASSES["P"],
                                  charge=threespndata.BEAD_CHARGES["P"],
                                  diameter=threespndata.BEAD_DIAMETERS["P"],
                                  element="PN1",
                                  hydrophobicity=0.0)
        self.sugar_particle2 = Particle("S", 4,  position=self.particle_positions[1],
                                  mass=threespndata.BEAD_MASSES["S"],
                                  charge=threespndata.BEAD_CHARGES["S"],
                                  diameter=threespndata.BEAD_DIAMETERS["S"],
                                  element="SD1",
                                  hydrophobicity=0)
    def tearDown(self):
        """clean up after tests.

        Returns
        -------
        None.

        """
        
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("BONDED", "ThreeSPNDihedralPotential")
        self.assertEqual(expected_value, self.potential.potential_type)
        
    def test_constants(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_constants = {}
        self.assertDictEqual(expected_constants, self.potential.constants)
    def test_functional_form(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertEqual("-k_phi * exp(- (theta- phi_0)^2/(2 * sigma^2))", self.potential.functional_form)
    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["phi"], self.potential.parameters)
    def test_openmm_potential(self):
        """Test expected potential is set.

        Returns
        -------
        None.

        """
        self.assertTrue(self.potential.openmm_potential is not None)
        
    def test_add_force(self):
        """Test expected force is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.phosphase_particle, self.sugar_particle,
                                 self.phosphase_particle2, self.sugar_particle2)
        self.potential.add_force(self.sugar_particle, self.phosphase_particle, self.sugar_particle2,self.phosphase_particle2)
        actual_potential = mm.XmlSerializer.serialize(self.potential.openmm_potential)
        expected_potential = """<?xml version="1.0" ?>
<Force energy="-k_phi * exp(- (theta- phi_0)^2/(2 * sigma^2))" forceGroup="3" name="CustomTorsionForce" type="CustomTorsionForce" usesPeriodic="0" version="3">
	<PerTorsionParameters>
		<Parameter name="phi_0"/>
	</PerTorsionParameters>
	<GlobalParameters>
		<Parameter default="6" name="k_phi"/>
		<Parameter default=".005235987755982988" name="sigma"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Torsions>
		<Torsion p1="0" p2="1" p3="3" p4="4" param1="-2.7015951491620225"/>
		<Torsion p1="1" p2="0" p3="4" p4="3" param1="-3.12710642079824"/>
	</Torsions>
</Force>
"""
        self.assertMultiLineEqual(expected_potential, actual_potential)
    def test_initialise_globalparameters(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        self.assertEqual(None, self.potential.initalise_globalparameters())
    def test_to_itp(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_line = "1 	 2 	 4 	 5 	 8 	 50 	 1"
        actual_line = self.potential.to_itp(particle1=self.phosphase_particle,
                                            particle2=self.sugar_particle,
                                            particle3=self.phosphase_particle2,
                                            particle4=self.sugar_particle2)
        self.assertEqual(expected_line, actual_line)
    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_dict ={'constants': {},
                        'functional_form': '-k_phi * exp(- (theta- phi_0)^2/(2 * sigma^2))',
                        'parameters': ['phi'],
                        'potential_type': ('BONDED', 'ThreeSPNDihedralPotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
