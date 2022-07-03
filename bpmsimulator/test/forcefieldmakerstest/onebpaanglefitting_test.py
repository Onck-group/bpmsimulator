# -*- coding: utf-8 -*-
"""
Script for 1BPA OpenMM forcefield creation tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.forcefieldmakers.onebpaanglefitting as angfit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBPAAngleFittingTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.example_file = sorted(onebpadata.get_angle_potential_filenames())[0]

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.example_file

    def test_tabulated_potential_information(self):
        """Test expected information produced.

        Returns
        -------
        None.

        """
        expected_keys = ["G", "GP", "P", "PP", "X", "XP"]
        data_points_per_type = 18001
        potential_information = angfit.tabulated_potential_information()
        self.assertListEqual(expected_keys, sorted(potential_information.keys()))
        for key, potential_data in potential_information.items():
            with self.subTest(key=key):
                self.assertEqual(data_points_per_type, len(potential_data))

    def test_get_angle_type_from_filename(self):
        """Test expected information produced.

        Returns
        -------
        None.

        """
        actual_number = angfit.get_angle_type_from_filename(self.example_file)
        self.assertEqual("1", actual_number)

    def test_angle_type_map(self):
        """Test expected information produced.

        Returns
        -------
        None.

        """
        expected_dict = {
            "1": "G",
            "2": "P",
            "3": "X",
            "12": "GP",
            "22": "PP",
            "32": "XP",
        }
        self.assertDictEqual(expected_dict, angfit.angle_type_map())

    def test_read_tabulated_data(self):
        """Test expected information produced.

        Returns
        -------
        None.

        """
        tabulated_data = angfit.read_tabulated_data(self.example_file)
        columns = ["Angle/Degrees", "V(theta)", "-dV(theta)", "Angle/Radians"]
        data_points_per_type = 18001
        self.assertListEqual(columns, tabulated_data.columns.to_list())
        self.assertEqual(data_points_per_type, len(tabulated_data))
