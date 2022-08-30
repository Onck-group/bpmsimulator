# -*- coding: utf-8 -*-
"""
Script for 3SPN OpenMM forcefield creation tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
import bpmsimulator.forcefieldmakers.threebpnffgenerator as threebpnffgenerator
import bpmsimulator.information.threebpndata as threebpndata
from simtk import unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class ThreeBPNffGeneratorTestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    threebpnffgenerator.update_openmm_element_definitions()

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None

    def test_update_openmm_element_definitions(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        self.assertTrue(threebpnffgenerator.app.Element.getByAtomicNumber(1151))
        self.assertEqual(
            "NC-3BPN", threebpnffgenerator.app.Element.getByAtomicNumber(1151).name
        )

    def test_element_name_from_lettercode(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            "NC-3BPN", threebpnffgenerator.element_name_from_lettercode("NC")
        )

    def test_element_symbol_from_lettercode(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            "NC1", threebpnffgenerator.element_symbol_from_lettercode("NC")
        )

    def test_create_bonded_potential(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        potential = threebpnffgenerator.create_bonded_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force forceGroup="1" name="HarmonicBondForce" type="HarmonicBondForce" usesPeriodic="0" version="2">
	<Bonds/>
</Force>
"""
        actual_xml = threebpnffgenerator.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_create_angle_potential(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        potential = threebpnffgenerator.create_angle_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force forceGroup="2" name="HarmonicAngleForce" type="HarmonicAngleForce" usesPeriodic="0" version="2">
	<Angles/>
</Force>
"""
        actual_xml = threebpnffgenerator.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_coulombic_potential_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss"""
        self.assertMultiLineEqual(
            expected_form, threebpnffgenerator.coloumbic_potential_form()
        )

    def test_create_coulombic_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        potential = threebpnffgenerator.create_coulombic_potential(1.0)
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="2.5" energy="step(r - 0.3) *potential;&#x0A;    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss" forceGroup="4" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="charge"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="1" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169688e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles/>
	<Exclusions/>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        actual_xml = threebpnffgenerator.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_dispersion_potential_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """4*epsilon*((sigma/r)^12-(sigma/r)^6);
sigma=0.5*(sigma1+sigma2);
epsilon=sqrt(epsilon1*epsilon2)"""
        self.assertMultiLineEqual(
            expected_form, threebpnffgenerator.dispersion_potentail_form()
        )

    def test_create_dispersion_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        potential = threebpnffgenerator.create_dispersion_potentail()
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="2.5" energy="4*epsilon*((sigma/r)^12-(sigma/r)^6);&#x0A;sigma=0.5*(sigma1+sigma2);&#x0A;epsilon=sqrt(epsilon1*epsilon2)" forceGroup="5" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="sigma"/>
		<Parameter name="epsilon"/>
	</PerParticleParameters>
	<GlobalParameters/>
	<EnergyParameterDerivatives/>
	<Particles/>
	<Exclusions/>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        actual_xml = threebpnffgenerator.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)
