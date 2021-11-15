# -*- coding: utf-8 -*-
"""
Script containing OnebpaCoulombPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
import simtk.openmm as mm
from bpmsimulator.classes.potential.threebpn.threebpncoulombpotential import ThreebpnCoulombPotential
import bpmsimulator.information.threebpndata as threebpndata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class ThreebpnCoulombPotentialTestCase(unittest.TestCase):
    """"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.potential = ThreebpnCoulombPotential(ion_concentration=150.0, temperature=300)
        self.particle_positions = np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]])
        self.phosphate_particle = Particle("NP", bead_id=0, position=self.particle_positions[0],
                                  mass=threebpndata.BEAD_MASSES["NP"],
                                  charge=threebpndata.BEAD_CHARGES["NP"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NP"],
                                  element="PN1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
        self.sugar_particle = Particle("NR", 1,  position=self.particle_positions[1],
                                  mass=threebpndata.BEAD_MASSES["NR"],
                                  charge=threebpndata.BEAD_CHARGES["NR"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NR"],
                                  element="SD1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
        self.base_particle = Particle("NA", 2, position=self.particle_positions[2],
                                  mass=threebpndata.BEAD_MASSES["NA"],
                                  charge=threebpndata.BEAD_CHARGES["NA"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NA"],
                                  element="AN1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ('COULOMBIC', 'ThreebpnCoulombPotential')
        self.assertEqual(expected_value, self.potential.potential_type)
    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.threebpn.ThreebpnCoulombPotential(150.0, 300)"
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)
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
        expected_form = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss"""
        self.assertMultiLineEqual(expected_form, self.potential.functional_form)
    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["r"], self.potential.parameters)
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
        self.potential.add_force(self.phosphate_particle)
        self.potential.add_force(self.sugar_particle)
        self.potential.add_force(self.base_particle)
        self.assertListEqual([-1.0,], list(self.potential.openmm_potential.getParticleParameters(0)))
        self.assertListEqual([0.0,], list(self.potential.openmm_potential.getParticleParameters(2)))
    def test_add_exclusion(self):
        """Test expected exclusion is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.phosphate_particle)
        self.potential.add_force(self.sugar_particle)
        self.potential.add_force(self.base_particle)
        self.potential.add_exclusion(self.phosphate_particle, self.sugar_particle)
        self.potential.add_exclusion(self.sugar_particle, self.base_particle)
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="2.5" energy="step(r - 0.3) *potential;&#x0A;    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss" forceGroup="4" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="charge"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="1.2732761593863513" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169688e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1="-1"/>
		<Particle param1="0"/>
		<Particle param1="0"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="0" p2="1"/>
		<Exclusion p1="1" p2="2"/>
	</Exclusions>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        self.assertMultiLineEqual(expected_xml, mm.XmlSerializer.serialize(self.potential.openmm_potential))
    def test_initialise_globalparameters(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        self.assertEqual(None, self.potential.initalise_globalparameters())

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss"""
        expected_dict ={'constants': {},
                        'functional_form': func_form, 
                        'parameters': ['r'],
                        'potential_type': ('COULOMBIC', 'ThreebpnCoulombPotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
