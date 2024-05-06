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
from bpmsimulator.classes.potential.uniform_angle_potential import (
    HarmonicAnglePotential,
)
from bpmsimulator.information import crowderdata
from bpmsimulator.classes.bead.particle import Particle


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class UniformAnglePotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = HarmonicAnglePotential(crowderdata.k_theta, crowderdata.EQUILIBRIUM_BOND_ANGLES["PEG"])
        
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("ANGLE", "HarmonicAnglePotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.HarmonicAnglePotential(1000, 170)"
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)

    def test_constants(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_constants = {
            "theta0": crowderdata.EQUILIBRIUM_BOND_ANGLES["PEG"],
            "ka": crowderdata.k_theta,
            
        }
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
        expected_line = "2 	 3 	 4 	 1 	 170.000 	 1000.000"
        actual_line = self.potential.to_itp(
            particle1=Particle("1", 1), particle2=Particle("2", 2), particle3=Particle("3", 3)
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
                "theta0": crowderdata.EQUILIBRIUM_BOND_ANGLES["PEG"],
                "ka": crowderdata.k_theta,
            },
            "functional_form": "Harmonic",
            'function_type': 1,
            "parameters": ["theta"],
            "potential_type": ("ANGLE", "HarmonicAnglePotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
        
        