# -*- coding: utf-8 -*-
"""
Script containing OnebpsDihedralPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from bpmsimulator.classes.potential.onebps.onebps_dihedral_potential import (
    OneBPSDihedralPotential,
)
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaAnglePotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = OneBPSDihedralPotential()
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
        expected_value = ('DIHEDRAL', 'OnebpsDihedralPotential')
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.onebps.OneBPSDihedralPotential()"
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
        self.assertEqual("tabular", self.potential.functional_form)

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
        expected_line = "3 	 2 	 3 	 2 	 8 	 41 	 1"
        actual_line = self.potential.to_itp(
            particle1=self.particle2,
            particle2=self.particle1,
            particle3=self.particle2,
            particle4=self.particle1,
        )
        self.assertEqual(expected_line, actual_line)

    def test__dihedral_type(self):
        """"""
        expected_value = 42
        actual_value = self.potential._dihedral_type(
            particle1=self.particle1,
            particle2=self.particle2,
            particle3=self.particle1,
            particle4=self.particle2,
        )
        self.assertEqual(expected_value, actual_value)


    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_dict = {
            "constants": {},
            "functional_form": "tabular",
            "parameters": ["phi"],
            "potential_type": ('DIHEDRAL', 'OnebpsDihedralPotential'),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
