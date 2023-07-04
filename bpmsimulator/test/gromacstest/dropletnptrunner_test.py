# -*- coding: utf-8 -*-
"""
Script containing dropletrunner test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import copy
import pytest
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.multimolecule.llpssystemassembler as llpsassember
import bpmsimulator.gromacs.dropletnptrunner as dropletnptrunner
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import (
    OnebpaAnglePotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import (
    OnebpaDihedralPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import (
    OnebpaNonbondedPotential,
)


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class DropletRunnerTestCase(unittest.TestCase):
    """Test case for droplet runner"""

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def setUp(self, openmock):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_json_file = (
            (parent_directory / "resources/jsonexamples/multimoleculesystem.json")
            .absolute()
            .as_posix()
        )
        self.example_mixed_json_file = (
            (parent_directory / "resources/jsonexamples/multimoleculemixed.json")
            .absolute()
            .as_posix()
        )
        self.expected_na_itp = (
            (parent_directory / "resources/threebpn/polyA10_3bpn.itp")
            .absolute()
            .as_posix()
        )
        self.expected_pdb = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp = (
            (parent_directory / "resources/onebpa/Nup49start.itp").absolute().as_posix()
        )
        self.expected_ndx = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.ndx")
            .absolute()
            .as_posix()
        )
        self.expected_forcefield_itp = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_mixed_forcefield_itp = (
            (parent_directory / "resources/multimolecule/forcefield1bpa3bpnmerged.itp")
            .absolute()
            .as_posix()
        )
        self.expected_top = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.top")
            .absolute()
            .as_posix()
        )
        self.expected_nonbonded = (
            (parent_directory / "resources/onebpa/onbpanonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_forcefield_itp = "forcefield.itp"
        self.actual_nonbonded = "nonbondedtable.xvg"
        self.actual_catpi_table = "nonbondedtable_RK_FYW.xvg"
        self.expected_protein_files = {
            "itpfiles": [self.expected_forcefield_itp, self.expected_itp],
            "ndx": self.expected_ndx,
            "pdb": self.expected_pdb,
            "top": self.expected_top,
        }
        self.actual_pdb = "multimolsystem.pdb"
        self.actual_itp = "Nup49start.itp"
        self.actual_na_itp = "polyA10.itp"
        self.actual_ndx = "system.ndx"
        self.actual_top_file = "multimolsystem.top"
        self.potentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "NONBONDED": OnebpaNonbondedPotential(150.0, 300.0),
        }
        self.expected_mixed_pdb = (
            (parent_directory / "resources/mixedmultiNup49short3polyA10_3.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_mixed_ndx = (
            (parent_directory / "resources/mixedmultiNup49short3polyA10_3.ndx")
            .absolute()
            .as_posix()
        )
        self.expected_mixed_top = (
            (parent_directory / "resources/mixedmultiNup49short3polyA10_3.top")
            .absolute()
            .as_posix()
        )

        self.expected_mixed_system_files = {
            "itpfiles": [
                self.expected_mixed_forcefield_itp,
                self.expected_itp,
                self.expected_na_itp,
            ],
            "ndx": self.expected_mixed_ndx,
            "pdb": self.expected_mixed_pdb,
            "top": self.expected_mixed_top,
        }
        self.mdp_files = {
            "small_EM": "small_EM.mdp",
            "small_EQ": "small_EQ.mdp",
            "small_EQ_NPT": "small_EQ_NPT.mdp",
            "large_EM": "large_EM.mdp",
            "large_EQ": "large_EQ.mdp",
        }
        self.produced_files = [
            self.actual_pdb,
            self.actual_itp,
            self.actual_na_itp,
            self.actual_ndx,
            self.actual_top_file,
            self.actual_forcefield_itp,
            self.actual_nonbonded,
            self.actual_catpi_table,
            "traj.dcd",
            *self.mdp_files.values(),
        ]

        self.system_data = llpsassember.create_multimolecule_gromacs_data(
            self.example_json_file,
            copy.deepcopy(self.potentials),
            mdpfiles=self.mdp_files,
        )

        self.expected_command_dict = {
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
                *self.system_data["bonded_potential_files"],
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
                *self.system_data["bonded_potential_files"],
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
                *self.system_data["bonded_potential_files"],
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
            'trjconv_cluster': [
                'gmx',
                'trjconv',
                '-f',
                'multimolsystem_smallWhole.pdb',
                '-s',
                'multimolsystem_smallEQ_NPT.tpr',
                '-o',
                'multimolsystem_smallCluster.pdb',
                '-pbc',
                'cluster',
                "-center", "<<EOF\n 0\n 0\n 0 EOF"
            ],
            "large_editconf": [
                "gmx",
                "editconf",
                "-f",
                "multimolsystem_smallCluster.pdb",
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
                *self.system_data["bonded_potential_files"],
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
                *self.system_data["bonded_potential_files"],
            ],
        }
        self.expected_mixed_command_dict = {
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
                "14.3",
                "14.3",
                "14.3",
                "-center",
                "7.15",
                "7.15",
                "7.15",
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
                *self.system_data["bonded_potential_files"],
                "-tablep",
                "nonbondedtable.xvg",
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
                *self.system_data["bonded_potential_files"],
                "-tablep",
                "nonbondedtable.xvg",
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
                *self.system_data["bonded_potential_files"],
                "-tablep",
                "nonbondedtable.xvg",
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
            'trjconv_cluster': [
                'gmx',
                'trjconv',
                '-f',
                'multimolsystem_smallWhole.pdb',
                '-s',
                'multimolsystem_smallEQ_NPT.tpr',
                '-o',
                'multimolsystem_smallCluster.pdb',
                '-pbc',
                'cluster',
                "-center", "<<EOF\n 0\n 0\n 0 EOF"
            ],
            "large_editconf": [
                "gmx",
                "editconf",
                "-f",
                "multimolsystem_smallCluster.pdb",
                "-o",
                "multimolsystem_large.pdb",
                "-c",
                "-pbc",
                "-bt",
                "cubic",
                "-box",
                "36.79511100359362",
                "36.79511100359362",
                "36.79511100359362",
                "-center",
                "18.39755550179681",
                "18.39755550179681",
                "18.39755550179681",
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
                *self.system_data["bonded_potential_files"],
                "-tablep",
                "nonbondedtable.xvg",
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
                *self.system_data["bonded_potential_files"],
                "-tablep",
                "nonbondedtable.xvg",
            ],
        }

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        for filename in self.produced_files:
            if os.path.isfile(filename):
                os.remove(filename)

    def test_create_full_gromacs_commands_from_inputtype_mixed(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        actual_dict = dropletnptrunner.create_full_gromacs_commands_from_inputtype(
            self.example_mixed_json_file,
            mdpfiles=self.mdp_files,
        )
        self.assertDictEqual(self.expected_mixed_command_dict, actual_dict)

    def test_create_full_gromacs_commands_from_inputtype(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        actual_dict = dropletnptrunner.create_full_gromacs_commands_from_inputtype(
            self.example_json_file,
            copy.deepcopy(self.potentials),
            mdpfiles=self.mdp_files,
        )
        self.assertDictEqual(self.expected_command_dict, actual_dict)

    def test_create_full_gromacs_commands(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        actual_dict = dropletnptrunner.create_full_gromacs_commands(self.system_data)
        self.assertDictEqual(self.expected_command_dict, actual_dict)

    def test_create_smallbox_editconf(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["small_editconf"]
        actual_commands = dropletnptrunner.create_smallbox_editconf(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_grompp_small_box_minimisation(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["small_EM_grompp"]
        actual_commands = dropletnptrunner.create_grompp_small_box_minimisation(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_mdrun_small_box_minimisation(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["small_EM_mdrun"]
        actual_commands = dropletnptrunner.create_mdrun_small_box_minimisation(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_grompp_small_box_equilibration(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["small_EQ_grompp"]
        actual_commands = dropletnptrunner.create_grompp_small_box_equilibration(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_mdrun_small_box_equilibration(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["small_EQ_mdrun"]
        actual_commands = dropletnptrunner.create_mdrun_small_box_equilibration(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_grompp_small_box_npt_equilibration(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["small_EQ_NPT_grompp"]
        actual_commands = dropletnptrunner.create_grompp_small_box_npt_equilibration(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_mdrun_small_box_npt_equilibration(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["small_EQ_NPT_mdrun"]
        actual_commands = dropletnptrunner.create_mdrun_small_box_npt_equilibration(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_trjconv_box_growth(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["trjconv"]
        actual_commands = dropletnptrunner.create_trjconv_box_growth(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_trjconv_cluster_box_growth(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["trjconv_cluster"]
        actual_commands = dropletnptrunner.create_trjconv_cluster_box_growth(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_editconf_box_growth(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["large_editconf"]
        actual_commands = dropletnptrunner.create_editconf_box_growth(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_grompp_large_box_minimisation(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["large_EM_grompp"]
        actual_commands = dropletnptrunner.create_grompp_large_box_minimisation(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_mdrun_large_box_minimisation(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["large_EM_mdrun"]
        actual_commands = dropletnptrunner.create_mdrun_large_box_minimisation(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_grompp_large_box_equilibration(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["large_EQ_grompp"]
        actual_commands = dropletnptrunner.create_grompp_large_box_equilibration(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_mdrun_large_box_equilibration(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["large_EQ_mdrun"]
        actual_commands = dropletnptrunner.create_mdrun_large_box_equilibration(
            self.system_data,
        )
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_new_filename(self):
        """test expected_commands are produced.

        Returns
        -------
        None.

        """
        expected_filename = "Nup49_lowchargebox.pdb"
        actual_filename = dropletnptrunner.create_new_filename(
            "Nup49_lowcharge.pdb", ".pdb", "box.pdb"
        )
        self.assertEqual(expected_filename, actual_filename)
