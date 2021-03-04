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

class ThreeSPNffGeneratorTestCase(unittest.TestCase):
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
        self.assertEqual("C-3BPN", threebpnffgenerator.app.Element.getByAtomicNumber(1151).name)
    def test_element_name_from_lettercode(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        self.assertEqual("C-3BPN", threebpnffgenerator.element_name_from_lettercode("C"))
    def test_element_symbol_from_lettercode(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        self.assertEqual("NC1", threebpnffgenerator.element_symbol_from_lettercode("C"))
    def test_create_bonded_potential(self):
        """Test expected infomration is generated.

        Returns
        -------
        None.

        """
        potential = threebpnffgenerator.create_bonded_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force forceGroup="1" type="HarmonicBondForce" usesPeriodic="0" version="2">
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
<Force forceGroup="2" type="HarmonicAngleForce" usesPeriodic="0" version="2">
	<Angles/>
</Force>
"""
        actual_xml = threebpnffgenerator.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)