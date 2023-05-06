# -*- coding: utf-8 -*-
"""
Script containing dropletrunner test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
from bpmsimulator.gromacs import lifetimerunner


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class LifetimeRunnerTestCase(unittest.TestCase):
    """Test case for contact lifetime runner"""

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def setUp(self, openmock):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.original_command_dict = {
            "small_editconf": [
                "gmx",
                "editconf",
                "-f",
                "multimolsystem.pdb",
                "-o",
                "multimolsystemsmallbox.pdb",
                "-c",
                "-pbc",
                "-bt",
                "cubic",
                "-box",
                "12.374537920628521",
                "12.374537920628521",
                "12.374537920628521",
                "-center",
                "6.1872689603142605",
                "6.1872689603142605",
                "6.1872689603142605",
            ],
            "small_EM_grompp": [
                "gmx",
                "grompp",
                "-f",
                "small_EM.mdp",
                "-c",
                "multimolsystemsmallbox.pdb",
                "-p",
                "multimolsystem.top",
                "-n",
                "system.ndx",
                "-o",
                "multimolsystem_smallEM.tpr",
                "-maxwarn",
                "4",
                "-po",
                "multimolsystem_smallEM.mdp",
            ],
            "small_EM_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "multimolsystem_smallEM.tpr",
                "-o",
                "multimolsystem_smallEM.trr",
                "-c",
                "multimolsystem_smallEM.pdb",
                "-g",
                "multimolsystem_smallEM.log",
                "-e",
                "multimolsystem_smallEM.edr",
                "-cpo",
                "multimolsystem_smallEM.cpt",
                "-cpi",
                "multimolsystem_smallEM.cpt",
                "-table",
                "nonbondedtable.xvg",
                "-tableb",
                "bondedtable.xvg",
            ],
            "small_EQ_grompp": [
                "gmx",
                "grompp",
                "-f",
                "small_EQ.mdp",
                "-c",
                "multimolsystem_smallEM.pdb",
                "-p",
                "multimolsystem.top",
                "-n",
                "system.ndx",
                "-o",
                "multimolsystem_smallEQ.tpr",
                "-maxwarn",
                "4",
                "-po",
                "multimolsystem_smallEQ.mdp",
            ],
            "small_EQ_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "multimolsystem_smallEQ.tpr",
                "-o",
                "multimolsystem_smallEQ.trr",
                "-c",
                "multimolsystem_smallEQ.pdb",
                "-g",
                "multimolsystem_smallEQ.log",
                "-e",
                "multimolsystem_smallEQ.edr",
                "-cpo",
                "multimolsystem_smallEQ.cpt",
                "-cpi",
                "multimolsystem_smallEQ.cpt",
                "-table",
                "nonbondedtable.xvg",
                "-tableb",
                "bondedtable.xvg",
            ],
            "small_EQ_NPT_grompp": [
                "gmx",
                "grompp",
                "-f",
                "small_EQ_NPT.mdp",
                "-c",
                "multimolsystem_smallEQ.pdb",
                "-p",
                "multimolsystem.top",
                "-n",
                "system.ndx",
                "-o",
                "multimolsystem_smallEQ_NPT.tpr",
                "-maxwarn",
                "4",
                "-po",
                "multimolsystem_smallEQ_NPT.mdp",
            ],
            "small_EQ_NPT_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "multimolsystem_smallEQ_NPT.tpr",
                "-o",
                "multimolsystem_smallEQ_NPT.trr",
                "-c",
                "multimolsystem_smallEQ_NPT.pdb",
                "-g",
                "multimolsystem_smallEQ_NPT.log",
                "-e",
                "multimolsystem_smallEQ_NPT.edr",
                "-cpo",
                "multimolsystem_smallEQ_NPT.cpt",
                "-cpi",
                "multimolsystem_smallEQ_NPT.cpt",
                "-table",
                "nonbondedtable.xvg",
                "-tableb",
                "bondedtable.xvg",
            ],
            "trjconv": [
                "gmx",
                "trjconv",
                "-f",
                "multimolsystem_smallEQ_NPT.pdb",
                "-s",
                "multimolsystem_smallEQ_NPT.tpr",
                "-o",
                "multimolsystem_smallWhole.pdb",
                "-pbc",
                "whole",
                "<<EOF\n 0\nEOF",
            ],
            "large_editconf": [
                "gmx",
                "editconf",
                "-f",
                "multimolsystem_smallWhole.pdb",
                "-o",
                "multimolsystem_large.pdb",
                "-c",
                "-pbc",
                "-bt",
                "cubic",
                "-box",
                "29.204298957195594",
                "29.204298957195594",
                "29.204298957195594",
                "-center",
                "14.602149478597797",
                "14.602149478597797",
                "14.602149478597797",
            ],
            "large_EM_grompp": [
                "gmx",
                "grompp",
                "-f",
                "large_EM.mdp",
                "-c",
                "multimolsystem_large.pdb",
                "-p",
                "multimolsystem.top",
                "-n",
                "system.ndx",
                "-o",
                "multimolsystem_largeEM.tpr",
                "-maxwarn",
                "4",
                "-po",
                "multimolsystem_largeEM.mdp",
            ],
            "large_EM_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "multimolsystem_largeEM.tpr",
                "-o",
                "multimolsystem_largeEM.trr",
                "-c",
                "multimolsystem_largeEM.pdb",
                "-g",
                "multimolsystem_largeEM.log",
                "-e",
                "multimolsystem_largeEM.edr",
                "-cpo",
                "multimolsystem_largeEM.cpt",
                "-cpi",
                "multimolsystem_largeEM.cpt",
                "-table",
                "nonbondedtable.xvg",
                "-tableb",
                "bondedtable.xvg",
            ],
            "large_EQ_grompp": [
                "gmx",
                "grompp",
                "-f",
                "large_EQ.mdp",
                "-c",
                "multimolsystem_largeEM.pdb",
                "-p",
                "multimolsystem.top",
                "-n",
                "system.ndx",
                "-o",
                "multimolsystem_largeEQ.tpr",
                "-maxwarn",
                "4",
                "-po",
                "multimolsystem_largeEQ.mdp",
            ],
            "large_EQ_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "multimolsystem_largeEQ.tpr",
                "-o",
                "multimolsystem_largeEQ.trr",
                "-c",
                "multimolsystem_largeEQ.pdb",
                "-g",
                "multimolsystem_largeEQ.log",
                "-e",
                "multimolsystem_largeEQ.edr",
                "-cpo",
                "multimolsystem_largeEQ.cpt",
                "-cpi",
                "multimolsystem_largeEQ.cpt",
                "-table",
                "nonbondedtable.xvg",
                "-tableb",
                "bondedtable.xvg",
            ],
        }
        self.expected_lifetime_command_dict = {
            "lifetime_trjconv": [
                "gmx",
                "trjconv",
                "-f",
                "multimolsystem_largeEQ.pdb",
                "-s",
                "multimolsystem_largeEQ.tpr",
                "-o",
                "multimolsystem_largeEQwhole.pdb",
                "-pbc",
                "whole",
                "-center",
                "<<EOF\n 0\n 0\n 0 EOF",
            ],
            "lifetime_grompp": [
                "gmx",
                "grompp",
                "-f",
                "lifetime_prod.mdp",
                "-c",
                "multimolsystem_largeEQwhole.pdb",
                "-p",
                "multimolsystem.top",
                "-n",
                "system.ndx",
                "-o",
                "multimolsystem_lifetime.tpr",
                "-maxwarn",
                "4",
                "-po",
                "multimolsystem_lifetime.mdp",
            ],
            "lifetime_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "multimolsystem_lifetime.tpr",
                "-o",
                "multimolsystem_lifetime.trr",
                "-c",
                "multimolsystem_lifetime.pdb",
                "-g",
                "multimolsystem_lifetime.log",
                "-e",
                "multimolsystem_lifetime.edr",
                "-cpo",
                "multimolsystem_lifetime.cpt",
                "-cpi",
                "multimolsystem_lifetime.cpt",
                "-table",
                "nonbondedtable.xvg",
                "-tableb",
                "bondedtable.xvg",
            ],
        }

    def test_create_full_gromacs_commands(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        actual_dict = lifetimerunner.create_full_gromacs_commands(
            self.original_command_dict, "droplet"
        )
        self.assertDictEqual(self.expected_lifetime_command_dict, actual_dict)

    def test_create_lifetime_trjconv(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        actual_commands = lifetimerunner.create_lifetime_trjconv(
            self.original_command_dict, "droplet"
        )
        self.assertListEqual(
            self.expected_lifetime_command_dict["lifetime_trjconv"], actual_commands
        )

    def test_create_grompp_lifetime_prod(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        actual_commands = lifetimerunner.create_grompp_lifetime_prod(
            self.original_command_dict, "droplet"
        )
        self.assertListEqual(
            self.expected_lifetime_command_dict["lifetime_grompp"], actual_commands
        )

    def test_create_mdrun_lifetime_prod(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        actual_commands = lifetimerunner.create_mdrun_lifetime_prod(
            self.original_command_dict, "droplet"
        )
        self.assertListEqual(
            self.expected_lifetime_command_dict["lifetime_mdrun"], actual_commands
        )
