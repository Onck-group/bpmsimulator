# -*- coding: utf-8 -*-
"""
Script containing OnebpsNonbondedPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import simtk.openmm as mm
from bpmsimulator.classes.potential.onebps.onebps_nonbonded_potential import (
    OnebpsNonbondedPotential,
)
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpanonbondedPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[3]
        self.example_file = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_file = (
            (parent_directory / "resources/onebpa/onebpanonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.expected_catpi_file = (
            (parent_directory / "resources/onebpa/onebpacatpinonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_filename = "nonbondedtable.xvg"
        self.potential = OnebpsNonbondedPotential(150, 300)
        self.particle1 = Particle(
            "LYS",
            1,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle2 = Particle(
            "LYS",
            2,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle3 = Particle(
            "LYS",
            3,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle4 = Particle(
            "PRO",
            4,
            charge=onebpadata.DEFAULT_CHARGE["P"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["P"],
        )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("NONBONDED", "OnebpsNonbondedPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = """"""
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
        expected_form = """
"""
        self.assertMultiLineEqual(expected_form, self.potential.functional_form)

    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["r"], self.potential.parameters)

    def test_create_bead_itp_contents(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        actual_contents = self.potential.create_bead_itp_contents()
        with open(self.example_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_create_tabulated_nonbonded_potentials(self, openmock):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        actual_filename = self.potential.create_tabulated_nonbonded_potentials(
            self.actual_filename, ion_conc=150, temperature=300, sigma=0.6
        )
        self.assertEqual(actual_filename, self.actual_filename)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """"""
        expected_dict = {
            "constants": {},
            "functional_form": func_form,
            "parameters": ["r"],
            "potential_type": ("NONBONDED", "OnebpsNonbondedPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
