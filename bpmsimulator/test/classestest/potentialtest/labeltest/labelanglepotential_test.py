# -*- coding: utf-8 -*-
"""
Script containing LabelAnglePotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
from openmm import unit
from openmm.unit.quantity import Quantity
from bpmsimulator.classes.potential.label.labelanglepotential import (
    LabelAnglePotential,
)
from bpmsimulator.information import labeldata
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
        self.potential = LabelAnglePotential()
        self.particle_positions = np.array(
            [[0.0, 0.0, 0.0], [0.0, 0.0, 3.9], [4.5, 0.0, 0.0]]
        )
        self.sulphate_particle = Particle(
            "DS",
            bead_id=0,
            position=self.particle_positions[0],
            mass=labeldata.BEAD_MASSES["DS"],
            charge=labeldata.BEAD_CHARGES["DS"],
            diameter=labeldata.BEAD_DIAMETERS["DS"],
            element="DS1",
            hydrophobicity=0.0,
        )
        self.fluorophor_particle = Particle(
            "DF",
            1,
            position=self.particle_positions[1],
            mass=labeldata.BEAD_MASSES["DF"],
            charge=labeldata.BEAD_CHARGES["DF"],
            diameter=labeldata.BEAD_DIAMETERS["DF"],
            element="DF1",
            hydrophobicity=0,
        )
        self.amide_particle = Particle(
            "DA",
            2,
            position=self.particle_positions[2],
            mass=labeldata.BEAD_MASSES["DA"],
            charge=labeldata.BEAD_CHARGES["DA"],
            diameter=labeldata.BEAD_DIAMETERS["DA"],
            element="DA1",
            hydrophobicity=0,
        )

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
        expected_value = ("ANGULAR", "LabelAnglePotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.label.LabelAnglePotential()"
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)

    def test_constants(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_constants = {
            "k_theta": Quantity(
                value=1000, unit=unit.kilojoule_per_mole / (unit.radian**2)
            )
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
        expected_line = "1 	 2 	 3 	 1 	 143.000 	 1000.000"
        actual_line = self.potential.to_itp(
            particle1=self.sulphate_particle,
            particle2=self.fluorophor_particle,
            particle3=self.amide_particle,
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
                "k_theta": Quantity(
                    value=1000, unit=unit.kilojoule_per_mole / (unit.radian**2)
                )
            },
            "functional_form": "Harmonic",
            "parameters": ["theta"],
            "potential_type": ("ANGULAR", "LabelAnglePotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
