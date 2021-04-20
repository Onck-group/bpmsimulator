# -*- coding: utf-8 -*-
"""
Script containing onebpabondedpotential test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import numpy as np
import bpmsimulator.tablegenerators.onebpanonbondedpotential as onebpanonpot

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaNonbondedPotentialTestCase(unittest.TestCase):
    """onebpanonbondedpotential test case."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        
        self.example_r_coords = np.array([0.2,0.3,0.5,0.75,1.0,1.5,2.0,4.0])
        self.example_k = onebpanonpot.ioncalc()
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_file = (parent_directory / "resources/onbpanonbonded.xvg").absolute().as_posix()
        self.actual_filename = "nonbondedtable.xvg"
        self.expected_catpi_file = (parent_directory / "resources/onebpacatpinonbonded.xvg").absolute().as_posix()
        self.actual_catpi_filename = "nonbondedcatpi.xvg"
    def tearDown(self):
        """

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)
        if os.path.isfile(self.actual_catpi_filename):
            os.remove(self.actual_catpi_filename)
    def test_create_non_bonded_potential_file(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        onebpanonpot.create_non_bonded_potential_file(self.actual_filename, 150, 300, 0.6)
        with open(self.actual_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_catpi_potential_file(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        onebpanonpot.create_catpi_potential_file(self.actual_catpi_filename, 150, 300, 0.45)
        with open(self.actual_catpi_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_catpi_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_generate_potentials(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        actual_contents = onebpanonpot.generate_potentials(150, 300, 0.6)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_generate_catpi_potentials(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        actual_contents = onebpanonpot.generate_catpi_potentials(150, 300, 0.45)
        with open(self.expected_catpi_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_r_coords(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(3001, len(onebpanonpot.r_coords()))
    def test_coulomb_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.000000e+00, 2.034359e+01, 3.834684e+00, 1.018609e+00,
                                    4.022244e-01, 1.084549e-01, 4.003580e-02, 1.534777e-03])
        actual_values = onebpanonpot.coulomb_energy_array(150, 300, self.example_r_coords)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_coulomb_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-10171.794936,   8254.453098,   1408.037357,    308.192269,
                                    146.884783,     34.209532,     19.250509,     19.250509])
        actual_values = onebpanonpot.coulomb_force_array(150, 300, self.example_r_coords)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_dispersion6_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-2.556667e+02, -8.500000e+01, -3.647979e+00, -1.677722e-01,
                                    -1.679616e-02, -6.553600e-04, -6.561000e-05, -2.562891e-07])
        actual_values = onebpanonpot.dispersion6_energy_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_dispersion6_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-1.706667e+03, -1.706667e+03, -4.777574e+01, -1.789570e+00,
                                    -1.343693e-01, -3.495253e-03, -2.624400e-04, -5.125781e-07])
        actual_values = onebpanonpot.dispersion6_force_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_dispersion12_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([9.386667e+02, 2.560000e+02, 4.299817e+00, 1.677722e-01,
                                    1.679616e-02, 6.553600e-04, 6.561000e-05, 2.562891e-07])
        actual_values = onebpanonpot.dispersion12_energy_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_dispersion12_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([6.826667e+03, 6.826667e+03, 6.879707e+01, 1.789570e+00,
                                    1.343693e-01, 3.495253e-03, 2.624400e-04, 5.125781e-07])
        actual_values = onebpanonpot.dispersion12_force_array(self.example_r_coords, 0.6)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_cation_pi_dispersion6_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-1.366875e+02, -4.556250e+01, -2.125764e+00, -1.866240e-01,
                                    -3.321506e-02, -2.916000e-03, -5.189854e-04, -8.109146e-06])
        actual_values = onebpanonpot.cation_pi_dispersion6_energy_array(self.example_r_coords, 0.45)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_cation_pi_dispersion6_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-9.112500e+02, -9.112500e+02, -2.550917e+01, -1.492992e+00,
                                    -1.992904e-01, -1.166400e-02, -1.556956e-03, -1.216372e-05])
        actual_values = onebpanonpot.cation_pi_dispersion6_force_array(self.example_r_coords, 0.45)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_cation_pi_dispersion12_energy_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([2.819180e+02, 7.688672e+01, 1.291402e+00, 5.038848e-02,
                                    5.044538e-03, 1.968300e-04, 1.970523e-05, 7.697354e-08])
        actual_values = onebpanonpot.cation_pi_dispersion12_energy_array(self.example_r_coords, 0.45)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
        
    def test_cation_pi_dispersion12_force_array(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([2.050313e+03, 2.050313e+03, 2.066243e+01, 5.374771e-01,
                                    4.035630e-02, 1.049760e-03, 7.882090e-05, 1.539471e-07])
        actual_values = onebpanonpot.cation_pi_dispersion12_force_array(self.example_r_coords, 0.45)
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
        

    def test_ioncalc(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        self.assertAlmostEqual(1.2732761593863513, self.example_k)
    def test_f(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([0.000000e+00, 2.034359e+01, 3.834684e+00, 1.018609e+00,
                                    4.022244e-01, 1.084549e-01, 4.003580e-02, 1.534777e-03])
        actual_values = [onebpanonpot.f(r, self.example_k) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_df(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-10171.794936,   8254.453098,   1408.037357,    308.192269,
                                    146.884783,     34.209532,     19.250509,     19.250509])
        actual_values = onebpanonpot.df([onebpanonpot.f(r, self.example_k) for r in self.example_r_coords])
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    
    def test_g_catpi(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-1.366875e+02, -4.556250e+01, -2.125764e+00, -1.866240e-01,
                                    -3.321506e-02, -2.916000e-03, -5.189854e-04, -8.109146e-06])
        actual_values = [onebpanonpot.g_catpi(r, 0.45) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_dg_catpi(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-9.112500e+02, -9.112500e+02, -2.550917e+01, -1.492992e+00,
                                    -1.992904e-01, -1.166400e-02, -1.556956e-03, -1.216372e-05])
        actual_values = [onebpanonpot.dg_catpi(r, 0.45) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
        
    def test_h_catpi(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([2.819180e+02, 7.688672e+01, 1.291402e+00, 5.038848e-02,
                                    5.044538e-03, 1.968300e-04, 1.970523e-05, 7.697354e-08])
        actual_values = [onebpanonpot.h_catpi(r, 0.45) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
        
    def test_dh_catpi(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([2.050313e+03, 2.050313e+03, 2.066243e+01, 5.374771e-01,
                                    4.035630e-02, 1.049760e-03, 7.882090e-05, 1.539471e-07])
        actual_values = [onebpanonpot.dh_catpi(r, 0.45) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
        

    def test_g_ali(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-2.556667e+02, -8.500000e+01, -3.647979e+00, -1.677722e-01,
                                    -1.679616e-02, -6.553600e-04, -6.561000e-05, -2.562891e-07])
        actual_values = [onebpanonpot.g_ali(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_dg_ali(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([-1.706667e+03, -1.706667e+03, -4.777574e+01, -1.789570e+00,
                                    -1.343693e-01, -3.495253e-03, -2.624400e-04, -5.125781e-07])
        actual_values = [onebpanonpot.dg_ali(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
    def test_h_ali(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([9.386667e+02, 2.560000e+02, 4.299817e+00, 1.677722e-01,
                                    1.679616e-02, 6.553600e-04, 6.561000e-05, 2.562891e-07])
        actual_values = [onebpanonpot.h_ali(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)

    def test_dh_ali(self):
        """Test expected output is produced.

        Returns
        -------
        None.

        """
        expected_values = np.array([6.826667e+03, 6.826667e+03, 6.879707e+01, 1.789570e+00,
                                    1.343693e-01, 3.495253e-03, 2.624400e-04, 5.125781e-07])
        actual_values = [onebpanonpot.dh_ali(r, 0.6) for r in self.example_r_coords]
        np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5)
        