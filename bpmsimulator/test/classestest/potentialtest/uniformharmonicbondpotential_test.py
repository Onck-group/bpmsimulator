# -*- coding: utf-8 -*-
"""
Script containing UniformHarmonicBondPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from openmm import unit
from openmm.unit.quantity import Quantity
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.bead.particle import Particle
from openmm.app import Atom
import openmm as mm

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class UniformHarmonicBondPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl)
        self.particle1 = Particle("K1", 0)
        self.particle2 = Particle("K1", 1)

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("BONDED", "UniformHarmonicBondPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.UniformHarmonicBondPotential(8038, 0.38)"
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)

    def test_constants(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_constants = {
            "b0": Quantity(value=0.38, unit=unit.nanometer),
            "kb": Quantity(
                value=8038, unit=unit.kilojoule_per_mole / (unit.nanometer**2)
            ),
        }
        self.assertDictEqual(expected_constants, self.potential.constants)

    def test_functional_form(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertEqual("kb(r-b0)^2", self.potential.functional_form)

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
        self.potential.add_force(self.particle1, self.particle2)
        actual_potential = mm.XmlSerializer.serialize(self.potential.openmm_potential)
        expected_potential = """<?xml version="1.0" ?>
<Force forceGroup="1" name="HarmonicBondForce" type="HarmonicBondForce" usesPeriodic="0" version="2">
	<Bonds>
		<Bond d=".38" k="8038" p1="0" p2="1"/>
	</Bonds>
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
        expected_line = "2 	 3 	 1 	 0.380 	 8038.000"
        actual_line = self.potential.to_itp(
            particle1=Particle("1", 1), particle2=Particle("2", 2)
        )
        self.assertEqual(expected_line, actual_line)

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_dict = {
            "constants": {
                "b0": Quantity(value=0.38, unit=unit.nanometer),
                "kb": Quantity(
                    value=8038, unit=unit.kilojoule_per_mole / (unit.nanometer**2)
                ),
            },
            "functional_form": "kb(r-b0)^2",
            "parameters": ["r"],
            "potential_type": ("BONDED", "UniformHarmonicBondPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
