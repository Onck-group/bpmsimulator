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
import bpmsimulator.forcefieldmakers.threespnffgenerator as threespnffgenerator
import bpmsimulator.information.threespndata as threespndata
from simtk import unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class ThreeSPNffGeneratorTestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    threespnffgenerator.update_openmm_element_definitions()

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
        self.assertTrue(threespnffgenerator.app.Element.getByAtomicNumber(1101))
        self.assertEqual(
            "C-3SPN", threespnffgenerator.app.Element.getByAtomicNumber(1101).name
        )

    def test_element_name_from_lettercode(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            "C-3SPN", threespnffgenerator.element_name_from_lettercode("C")
        )

    def test_element_symbol_from_lettercode(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        self.assertEqual("CN1", threespnffgenerator.element_symbol_from_lettercode("C"))

    def test_bonded_potential_form(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        expected_form = """k_b * (r - r0)^2 + 100 * k_b * (r- r0)^4"""
        self.assertMultiLineEqual(
            expected_form, threespnffgenerator.bonded_potential_form()
        )

    def test_create_bonded_potential(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        potential = threespnffgenerator.create_bonded_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force energy="k_b * (r - r0)^2 + 100 * k_b * (r- r0)^4" forceGroup="1" name="CustomBondForce" type="CustomBondForce" usesPeriodic="0" version="3">
	<PerBondParameters>
		<Parameter name="r0"/>
	</PerBondParameters>
	<GlobalParameters>
		<Parameter default="60" name="k_b"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Bonds/>
</Force>
"""
        actual_xml = threespnffgenerator.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_create_angle_potential(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        potential = threespnffgenerator.create_angle_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force forceGroup="2" name="HarmonicAngleForce" type="HarmonicAngleForce" usesPeriodic="0" version="2">
	<Angles/>
</Force>
"""
        actual_xml = threespnffgenerator.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_torsion_potential_form(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        expected_form = """-k_phi * exp(- (theta- phi_0)^2/(2 * sigma^2))"""
        self.assertMultiLineEqual(
            expected_form, threespnffgenerator.torsion_potential_form()
        )

    def test_create_torsion_potential(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        potential = threespnffgenerator.create_torsion_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force energy="-k_phi * exp(- (theta- phi_0)^2/(2 * sigma^2))" forceGroup="3" name="CustomTorsionForce" type="CustomTorsionForce" usesPeriodic="0" version="3">
	<PerTorsionParameters>
		<Parameter name="phi_0"/>
	</PerTorsionParameters>
	<GlobalParameters>
		<Parameter default="6" name="k_phi"/>
		<Parameter default=".005235987755982988" name="sigma"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Torsions/>
</Force>
"""
        actual_xml = threespnffgenerator.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)
