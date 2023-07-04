# -*- coding: utf-8 -*-
"""
Script containing OnebpsBondedPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from bpmsimulator.classes.potential.onebps.onebps_bonded_potential import (
    OneBPSBondedPotential,
)
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpsBondedPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = OneBPSBondedPotential()
        self.particle1 = Particle("SG",1,)
        self.particle2 = Particle("SN", 2)
        self.particle3 = Particle("SA", 3)
        self.particle4 = Particle("SS", 4)

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("BONDED", "OneBPSBondedPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.onebps.OneBPSBondedPotential(kb=8038)"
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
        self.assertEqual("kb(r-b0)^2", self.potential.functional_form)

    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["r"], self.potential.parameters)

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
        expected_line = "2 	 3 	 1 	 0.560 	 8038.000"
        actual_line = self.potential.to_itp(
            particle1=self.particle1,
            particle2=self.particle2
        )
        self.assertEqual(expected_line, actual_line)
        expected_line = "3 	 2 	 1 	 0.490 	 8038.000"
        actual_line = self.potential.to_itp(
            particle1=self.particle2,
            particle2=self.particle1
        )
        self.assertEqual(expected_line, actual_line)

        expected_line = "2 	 4 	 1 	 0.560 	 8038.000"
        actual_line = self.potential.to_itp(
            particle1=self.particle1,
            particle2=self.particle3
        )
        self.assertEqual(expected_line, actual_line)
        expected_line = "4 	 2 	 1 	 0.490 	 8038.000"
        actual_line = self.potential.to_itp(
            particle1=self.particle3,
            particle2=self.particle1
        )
        self.assertEqual(expected_line, actual_line)

        expected_line = "2 	 5 	 1 	 0.560 	 8038.000"
        actual_line = self.potential.to_itp(
            particle1=self.particle1,
            particle2=self.particle4
        )
        self.assertEqual(expected_line, actual_line)
        expected_line = "5 	 2 	 1 	 0.490 	 8038.000"
        actual_line = self.potential.to_itp(
            particle1=self.particle4,
            particle2=self.particle1
        )
        self.assertEqual(expected_line, actual_line)

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_dict = {
            "constants": {},
            "functional_form": "kb(r-b0)^2",
            "parameters": ["r"],
            "potential_type": ("BONDED", "OneBPSBondedPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
