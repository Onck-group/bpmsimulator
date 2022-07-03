# -*- coding: utf-8 -*-
"""
Script containing mdpfile maker test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import bpmsimulator.gromacs.mdpfilemaker as mdpfilemaker

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class MDPFileMakerTestCase(unittest.TestCase):
    """MDP file maker test case."""

    def setUp(self):
        """Set up before tests

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_mdp_files = {
            "EM": (parent_directory / "resources/expected_em.mdp")
            .absolute()
            .as_posix(),
            "EQ": (parent_directory / "resources/expected_eq.mdp")
            .absolute()
            .as_posix(),
            "MD": (parent_directory / "resources/expected_md.mdp")
            .absolute()
            .as_posix(),
        }
        self.expected_droplet_mdp_files = {
            "small_EM": (parent_directory / "resources/mdpfiles/droplet/small_EM.mdp")
            .absolute()
            .as_posix(),
            "small_EQ": (parent_directory / "resources/mdpfiles/droplet/small_EQ.mdp")
            .absolute()
            .as_posix(),
            "small_EQ_NPT": (
                parent_directory / "resources/mdpfiles/droplet/small_EQ_NPT.mdp"
            )
            .absolute()
            .as_posix(),
            "large_EM": (parent_directory / "resources/mdpfiles/droplet/small_EM.mdp")
            .absolute()
            .as_posix(),
            "large_EQ": (parent_directory / "resources/mdpfiles/droplet/large_EQ.mdp")
            .absolute()
            .as_posix(),
        }
        self.expected_droplet_no_npt_mdp_files = {
            "small_EM": (parent_directory / "resources/mdpfiles/droplet/small_EM.mdp")
            .absolute()
            .as_posix(),
            "small_EQ": (
                parent_directory / "resources/mdpfiles/droplet/small_EQ_nonpt.mdp"
            )
            .absolute()
            .as_posix(),
            "large_EM": (parent_directory / "resources/mdpfiles/droplet/small_EM.mdp")
            .absolute()
            .as_posix(),
            "large_EQ": (parent_directory / "resources/mdpfiles/droplet/large_EQ.mdp")
            .absolute()
            .as_posix(),
        }
        self.expected_slab_mdp_files = {
            "small_EM": (parent_directory / "resources/mdpfiles/droplet/small_EM.mdp")
            .absolute()
            .as_posix(),
            "small_EQ": (parent_directory / "resources/mdpfiles/droplet/small_EQ.mdp")
            .absolute()
            .as_posix(),
            "small_EQ_NPT": (
                parent_directory / "resources/mdpfiles/droplet/small_EQ_NPT_slab.mdp"
            )
            .absolute()
            .as_posix(),
            "large_EM": (parent_directory / "resources/mdpfiles/droplet/small_EM.mdp")
            .absolute()
            .as_posix(),
            "large_EQ": (parent_directory / "resources/mdpfiles/droplet/large_EQ.mdp")
            .absolute()
            .as_posix(),
        }
        self.actual_mdp_files = {
            "EM": "EM_chain.mdp",
            "EQ": "EQ_chain.mdp",
            "MD": "MD_chain.mdp",
        }

        self.droplet_mdp_files = {
            "small_EM": "small_EM.mdp",
            "small_EQ": "small_EQ.mdp",
            "small_EQ_NPT": "small_EQ_NPT.mdp",
            "large_EM": "large_EM.mdp",
            "large_EQ": "large_EQ.mdp",
        }
        self.droplet_no_npt_mdp_files = {
            "small_EM": "small_EM.mdp",
            "small_EQ": "small_EQ.mdp",
            "large_EM": "large_EM.mdp",
            "large_EQ": "large_EQ.mdp",
        }
        self.slab_mdp_files = {
            "small_EM": "small_EM.mdp",
            "small_EQ": "small_EQ.mdp",
            "small_EQ_NPT": "small_EQ_NPT.mdp",
            "large_EM": "large_EM.mdp",
            "large_EQ": "large_EQ.mdp",
        }

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        for filename in [
            *self.actual_mdp_files.values(),
            *self.droplet_mdp_files.values(),
        ]:
            if os.path.isfile(filename):
                os.remove(filename)

    def test_process_mdp_data(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """
        self.assertDictEqual(
            {}, mdpfilemaker.process_mdp_data("singlemol", "AAstring", mdpfiles={})
        )
        actual_mdp_files = mdpfilemaker.process_mdp_data(
            "singlemol", "AAstring", mdpsettings={}
        )
        self.assertDictEqual(self.actual_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(self.expected_mdp_files[mdp_type], "r") as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_process_mdp_data_droplet(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """
        actual_mdp_files = mdpfilemaker.process_mdp_data(
            "droplet",
            "JSON",
            cationpi=True,
        )
        self.assertDictEqual(self.droplet_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(self.expected_droplet_mdp_files[mdp_type], "r") as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_process_mdp_data_droplet_no_npt(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """
        actual_mdp_files = mdpfilemaker.process_mdp_data(
            "droplet_no_npt",
            "JSON",
            cationpi=True,
        )
        self.assertDictEqual(self.droplet_no_npt_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(
                    self.expected_droplet_no_npt_mdp_files[mdp_type], "r"
                ) as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_process_mdp_data_slab(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """
        actual_mdp_files = mdpfilemaker.process_mdp_data(
            "slab",
            "JSON",
            cationpi=True,
        )
        self.assertDictEqual(self.slab_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(self.expected_slab_mdp_files[mdp_type], "r") as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_mdp_files(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """

        actual_mdp_files = mdpfilemaker.create_mdp_files(
            "singlemol", {}, temperature=300
        )
        self.assertDictEqual(self.actual_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(self.expected_mdp_files[mdp_type], "r") as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_single_mol_mdp_files(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """
        actual_mdp_files = mdpfilemaker.create_single_mol_mdp_files({}, temperature=300)
        self.assertDictEqual(self.actual_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(self.expected_mdp_files[mdp_type], "r") as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)
