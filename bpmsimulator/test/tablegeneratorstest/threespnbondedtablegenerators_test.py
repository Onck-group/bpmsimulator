# -*- coding: utf-8 -*-
"""
Script for 3SPN bonded and torsion potential table creation tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
from simtk import unit
import pandas
import numpy as np
import bpmsimulator.tablegenerators.threespnbondedtablegenerators as threespnbondedtablegenerators
import bpmsimulator.information.threespndata as threespndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class ThreeSPNBondedTableGeneratorsTestCase(unittest.TestCase):
    """Test case for threespnbondedtablegenerators"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_bonded_table = (
            (parent_directory / "resources/threespn/expected_bondST.xvg")
            .absolute()
            .as_posix()
        )
        self.expected_torsion_table = (
            (parent_directory / "resources/threespn/expected_torsion.xvg")
            .absolute()
            .as_posix()
        )
        self.bond_type = "ST"
        self.k_b = threespndata.k_b.value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer**2
        )
        self.r_0 = threespndata.EQUILIBRIUM_BOND_LENGTHS[self.bond_type].value_in_unit(
            unit.nanometer
        )
        self.k_phi = threespndata.k_phi.value_in_unit(unit.kilojoule_per_mole)
        self.torsion_type = "5PSPS3"
        self.phi_0 = threespndata.EQUILBRIUM_TORSION_ANGLES[
            self.torsion_type
        ].value_in_unit(unit.degree)
        self.sigma = threespndata.TORSION_SIGMA.value_in_unit(unit.degree)
        self.example_file_stem = ""
        self.actual_bond_filename = (
            threespnbondedtablegenerators.create_output_filename(
                self.example_file_stem, self.bond_type
            )
        )
        self.actual_torsion_filename = (
            threespnbondedtablegenerators.create_output_filename(
                self.example_file_stem, self.torsion_type, potential_type="torsion"
            )
        )
        self.example_file_stem_path = pathlib.Path(self.example_file_stem)

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_bond_filename):
            os.remove(self.actual_bond_filename)
        if os.path.isfile(self.actual_torsion_filename):
            os.remove(self.actual_torsion_filename)

    def test_create_bonded_potential_from_type(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        threespnbondedtablegenerators.create_bonded_potential_from_type(
            self.example_file_stem, self.bond_type
        )
        with open(self.expected_bonded_table, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(self.actual_bond_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_torsion_potentialfrom_type(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        threespnbondedtablegenerators.create_torsion_potentialfrom_type(
            self.example_file_stem, self.torsion_type
        )
        with open(self.expected_torsion_table, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(self.actual_torsion_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_output_filename(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        actual_path = pathlib.Path(self.actual_bond_filename)
        self.assertEqual("table_b53.xvg", actual_path.name)
        self.assertEqual(
            self.example_file_stem_path.absolute().as_posix(),
            actual_path.parent.absolute().as_posix(),
        )

    def test_create_bonded_potential_table(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        threespnbondedtablegenerators.create_bonded_potential_table(
            self.actual_bond_filename, self.r_0, self.k_b
        )
        with open(self.expected_bonded_table, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(self.actual_bond_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_torsion_potential_table(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        threespnbondedtablegenerators.create_torsion_potential_table(
            self.actual_torsion_filename, self.k_phi, self.phi_0, self.sigma
        )
        with open(self.expected_torsion_table, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(self.actual_torsion_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_bond_potentials(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        actual_contents = threespnbondedtablegenerators.generate_bond_potentials(
            self.r_0, self.k_b
        )
        with open(self.expected_bonded_table, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_torsion_potentials(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        actual_contents = threespnbondedtablegenerators.generate_torsion_potentials(
            self.k_phi, self.phi_0, self.sigma
        )
        with open(self.expected_torsion_table, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_bonded_potential_array(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            50002,
            len(
                threespnbondedtablegenerators.generate_bonded_potential_array(
                    self.r_0, self.k_b
                )
            ),
        )

    def test_generate_neg_bonded_force_array(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            50002,
            len(
                threespnbondedtablegenerators.generate_neg_bonded_force_array(
                    self.r_0, self.k_b
                )
            ),
        )

    def test_generate_torsion_potential_array(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            36001,
            len(
                threespnbondedtablegenerators.generate_neg_torsion_force_array(
                    self.k_phi, self.phi_0, self.sigma
                )
            ),
        )

    def test_generate_neg_torsion_force_array(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            36001,
            len(
                threespnbondedtablegenerators.generate_neg_torsion_force_array(
                    self.k_phi, self.phi_0, self.sigma
                )
            ),
        )

    def test_generate_r_array(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(50002, len(threespnbondedtablegenerators.generate_r_array()))

    def test_generate_phi_array(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        self.assertEqual(36001, len(threespnbondedtablegenerators.generate_phi_array()))

    def test_calculate_neg_bond_force(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        expected_value = 54.60994245600007
        actual_value = threespnbondedtablegenerators.calculate_neg_bond_force(
            0.3, self.r_0, self.k_b
        )
        self.assertAlmostEqual(expected_value, actual_value)

    def test_calculate_bond_potential(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        expected_value = 2.0473968395046036
        actual_value = threespnbondedtablegenerators.calculate_bond_potential(
            0.3, self.r_0, self.k_b
        )
        self.assertAlmostEqual(expected_value, actual_value)

    def test_calculate_neg_torsion_force(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        expected_value = 0.0
        actual_value = threespnbondedtablegenerators.calculate_neg_torsion_force(
            0.0, self.k_phi, self.phi_0, self.sigma
        )
        self.assertAlmostEqual(expected_value, actual_value)

    def test_calculate_torsion_potential(self):
        """Test expected data is generated.

        Returns
        -------
        None.

        """
        expected_value = 0.0
        actual_value = threespnbondedtablegenerators.calculate_torsion_potential(
            0.0, self.k_phi, self.phi_0, self.sigma
        )
        self.assertAlmostEqual(expected_value, actual_value)
