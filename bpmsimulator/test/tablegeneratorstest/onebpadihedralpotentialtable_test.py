# -*- coding: utf-8 -*-
"""
Script for 1BPA dihedral potetial table creation tests.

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
import bpmsimulator.tablegenerators.onebpadihedralpotentialtable as onebpadihedraltablegen
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBpaDihedralPotentialTableTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        gly_gly_file = (
            (onebpadata.RESOURCES_PATH / "1bpatables/table_d11.xvg")
            .absolute()
            .as_posix()
        )
        self.glygly_dframe = self.read_xvg_filetable(gly_gly_file)

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """

    def read_xvg_filetable(self, filename):
        """Helper funtcion to read a

        Parameters
        ----------
        filename : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
        processed_lines = []
        with open(filename, "r") as filein:
            for line in filein:
                processed_lines.append([float(value) for value in line.split()])
        LOGGER.debug("processed file contents:")
        LOGGER.debug(processed_lines)
        return pandas.DataFrame(
            data=np.array(processed_lines), columns=["angle", "Potential", "Gradient"]
        )

    @unittest.skip("Not implemented")
    def test_calculate_potential_all_theta(self):
        """Test expected values are generated.

        Returns
        -------
        None.

        """
        self.fail("Not implemented")

    @unittest.skip("Coefficients do not generate correct value.")
    def test_calculate_dihedral_potential(self):
        """Test expected values are generated.

        Returns
        -------
        None.

        """
        LOGGER.info("dataframe: %s", self.glygly_dframe)
        input_theta = self.glygly_dframe["angle"][0]
        expected_potential = self.glygly_dframe["Potential"][0]
        dihedral_parameters = onebpadihedraltablegen.dihedral_parameters()["GG"]
        actual_potential = onebpadihedraltablegen.calculate_dihedral_potential(
            input_theta, **dihedral_parameters
        )
        self.assertAlmostEqual(expected_potential, actual_potential)

    def test_dihedral_potential_parameters(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        dihedral_parameters = onebpadihedraltablegen.dihedral_parameters()
        self.assertEqual(9, len(dihedral_parameters))
        dihedral_types = ["GG", "GP", "GX", "PG", "PP", "PX", "XG", "XP", "XX"]
        self.assertListEqual(dihedral_types, sorted(dihedral_parameters))
        expected_gg_parameters = {
            "a1": -0.05,
            "a2": 0.03,
            "a3": -0.2,
            "a4": 1.81,
            "a5": -0.06,
            "a6": -0.03,
            "a7": -0.12,
            "a8": 0.17,
            "a9": 0.03,
            "a10": -0.04,
            "a11": -0.01,
            "a12": 0.02,
            "a13": 14.96,
        }
        self.assertDictEqual(expected_gg_parameters, dihedral_parameters["GG"])
