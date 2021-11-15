# -*- coding: utf-8 -*-
"""
Script containing ThreeSPNAnglePotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
from openmm import unit
from openmm.unit.quantity import Quantity
from bpmsimulator.classes.potential.threebpn.threebpnanglepotential import ThreeBPNAnglePotential
import bpmsimulator.information.threebpndata as threebpndata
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
        self.potential = ThreeBPNAnglePotential()
        self.particle_positions = np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]])
        self.phosphase_particle = Particle("NP", bead_id=0, position=self.particle_positions[0],
                                  mass=threebpndata.BEAD_MASSES["NP"],
                                  charge=threebpndata.BEAD_CHARGES["NP"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NP"],
                                  element="NP1",
                                  hydrophobicity=0.0)
        self.sugar_particle = Particle("NR", 1,  position=self.particle_positions[1],
                                  mass=threebpndata.BEAD_MASSES["NR"],
                                  charge=threebpndata.BEAD_CHARGES["NR"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NR"],
                                  element="SD1",
                                  hydrophobicity=0)
        self.base_particle = Particle("NA", 2, position=self.particle_positions[2],
                                  mass=threebpndata.BEAD_MASSES["NA"],
                                  charge=threebpndata.BEAD_CHARGES["NA"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NA"],
                                  element="NA1",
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
        expected_value = ("ANGULAR", "ThreeBPNAnglePotential")
        self.assertEqual(expected_value, self.potential.potential_type)
    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.threebpn.ThreeBPNAnglePotential()"
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)
    def test_constants(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_constants = {'k_theta': Quantity(value=1000, unit=unit.kilojoule_per_mole/(unit.radian**2))}
        self.assertDictEqual(expected_constants, self.potential.constants)
    def test_functional_form(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertEqual("Harmonic", self.potential.functional_form)
    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["theta"], self.potential.parameters)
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
        self.potential.add_force(self.phosphase_particle, self.sugar_particle, self.base_particle)
        self.potential.add_force( self.base_particle, self.sugar_particle, self.phosphase_particle)
        actual_potential = mm.XmlSerializer.serialize(self.potential.openmm_potential)
        expected_potential = """<?xml version="1.0" ?>
<Force forceGroup="2" name="HarmonicAngleForce" type="HarmonicAngleForce" usesPeriodic="0" version="2">
	<Angles>
		<Angle a="91.1" k="1000" p1="0" p2="1" p3="2"/>
		<Angle a="100.8" k="1000" p1="2" p2="1" p3="0"/>
	</Angles>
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
        expected_line = "1 	 2 	 3 	 1 	 91.100 	 1000.000"
        actual_line = self.potential.to_itp(particle1=self.phosphase_particle,
                                            particle2=self.sugar_particle,
                                            particle3=self.base_particle)
        self.assertEqual(expected_line, actual_line)
    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_dict ={'constants': {'k_theta': Quantity(value=1000, unit=unit.kilojoule_per_mole/(unit.radian**2))},
                        'functional_form': 'Harmonic',
                        'parameters': ['theta'],
                        'potential_type': ('ANGULAR', 'ThreeBPNAnglePotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
