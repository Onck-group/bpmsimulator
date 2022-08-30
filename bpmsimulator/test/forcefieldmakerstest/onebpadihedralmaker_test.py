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
import bpmsimulator.forcefieldmakers.onebpadihedralmaker as onebpadihedralmaker

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBPADihedralMakerTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.example_file = sorted(onebpadata.get_dihedral_potential_filenames())[0]

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.example_file

    def test_create_2D_dihedral_function(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        angle_func = (
            onebpadihedralmaker.create_2D_dihedral_function().getFunctionParameters()
        )
        self.assertEqual(9 * 36001, len(angle_func[2]))
        self.assertEqual(9, angle_func[0])
        self.assertEqual(36001, angle_func[1])

    def test_tabulated_potential_information(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_keys = ["GG", "GP", "GX", "PG", "PP", "PX", "XG", "XP", "XX"]
        data_points_per_type = 36001
        potential_information = onebpadihedralmaker.tabulated_potential_information()
        self.assertListEqual(expected_keys, sorted(potential_information.keys()))
        for key, potential_data in potential_information.items():
            with self.subTest(key=key):
                self.assertEqual(data_points_per_type, len(potential_data))

    def test_get_dihedral_type_from_filename(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        actual_number = onebpadihedralmaker.get_dihedral_type_from_filename(
            self.example_file
        )
        self.assertEqual("10", actual_number)

    def test_dihedral_type_map(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_dict = {
            "11": "GG",
            "12": "GP",
            "13": "GX",
            "21": "PG",
            "22": "PP",
            "23": "PX",
            "31": "XG",
            "32": "XP",
            "33": "XX",
        }
        self.assertDictEqual(expected_dict, onebpadihedralmaker.dihedral_type_map())

    def test_read_tabulated_data(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        tabulated_data = onebpadihedralmaker.read_tabulated_data(self.example_file)
        columns = ["Angle/Degrees", "V(phi)", "-dV(phi)", "Angle/Radians"]
        data_points_per_type = 36001
        self.assertListEqual(columns, tabulated_data.columns.to_list())
        self.assertEqual(data_points_per_type, len(tabulated_data))
