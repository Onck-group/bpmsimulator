# -*- coding: utf-8 -*-
"""
Script containing LabelBondPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np


from bpmsimulator.classes.potential.label.labelbondedpotential import (
    LabelBondedPotential,
)
from bpmsimulator.information import labeldata
from bpmsimulator.classes.bead.particle import Particle

import openmm as mm

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreebpnbondedPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = LabelBondedPotential()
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

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("BONDED", "LabelBondedPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.label.LabelBondedPotential(kb=10000)"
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
        expected_line = "1 	 2 	 1 	 0.380 	 10000.000"
        actual_line = self.potential.to_itp(
            particle1=self.sulphate_particle, particle2=self.fluorophor_particle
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
            "potential_type": ("BONDED", "LabelBondedPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
