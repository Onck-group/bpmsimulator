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
from bpmsimulator.classes.potential.uniform_torsion_potential import (
    UniformDihedralPotential
)
from bpmsimulator.information import crowderdata
from bpmsimulator.classes.bead.particle import Particle


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class UniformDihedralPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = UniformDihedralPotential(10,
                                                70)
        
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("DIHEDRAL", "DihedralPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.UniformDihedralPotential(10, 70)"
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)

    def test_constants(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_constants = {
            "phi0": 70 *unit.degree,
            "kd": 10 * unit.kilojoule_per_mole,
            
        }
        self.assertDictEqual(expected_constants, self.potential.constants)

    def test_functional_form(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertEqual("Sinusoidal", self.potential.functional_form)

    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["phi"], self.potential.parameters)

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
        expected_line = "2 	 3 	 4 	 5 	 1 	 70.000 	 10.000"
        actual_line = self.potential.to_itp(
            particle1=Particle("1", 1), particle2=Particle("2", 2), particle3=Particle("3", 3),
            particle4=Particle("4", 4)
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
                "phi0": 70 *unit.degree,
                "kd": 10 * unit.kilojoule_per_mole,
            },
            "functional_form": "Sinusoidal",
            'function_type': 1,
            "parameters": ["phi"],
            "potential_type": ("DIHEDRAL", "DihedralPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
        
        