# -*- coding: utf-8 -*-
"""
Script containing singlemolrunner test case.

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
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaassembler
import bpmsimulator.gromacs.singlemolrunner as singlemolrunner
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


class SingleMolRunnerTestCase(unittest.TestCase):
    """Test case for single mol runner"""

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def setUp(self, openmock):
        """Set up for tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/onebpa/Nup49start.txt").absolute().as_posix()
        )
        self.expected_pdb = (
            (parent_directory / "resources/onebpa/Nup49start.pdb").absolute().as_posix()
        )
        self.expected_itp = (
            (parent_directory / "resources/onebpa/Nup49start.itp").absolute().as_posix()
        )
        self.expected_ndx = (
            (parent_directory / "resources/onebpa/Nup49start.ndx").absolute().as_posix()
        )
        self.expected_forcefield_itp = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_top = (
            (parent_directory / "resources/onebpa/Nup49start.top").absolute().as_posix()
        )
        self.expected_nonbonded = (
            (parent_directory / "resources/onebpa/onebpanonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.json_filename = (
            (parent_directory / "resources/jsonexamples/singlemolsystem.json")
            .absolute()
            .as_posix()
        )
        self.actual_forcefield_itp = "forcefield.itp"
        self.expected_protein_files = {
            "itpfiles": [self.expected_forcefield_itp, self.expected_itp],
            "ndx": self.expected_ndx,
            "pdb": self.expected_pdb,
            "top": self.expected_top,
        }
        self.actual_pdb = "Nup49start.pdb"
        self.actual_itp = "Nup49start.itp"
        self.actual_ndx = "Nup49start.ndx"
        self.actual_top_file = "nup49chain.top"
        self.actual_nonbonded = "nonbondedtable.xvg"
        self.potentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "NONBONDED": OnebpaNonbondedPotential(150.0, 300),
        }
        self.actual_mdp_files = {
            "EM": "EM_chain.mdp",
            "EQ": "EQ_chain.mdp",
            "MD": "MD_chain.mdp",
        }
        self.protein_dict = onebpaassembler.assemble_gromacs_onebpa_protein(
            self.example_file,
            copy.deepcopy(self.potentials),
            top_filename=self.actual_top_file,
            mdpfiles=self.actual_mdp_files,
        )
        self.produced_files = [
            self.actual_pdb,
            self.actual_itp,
            self.actual_ndx,
            self.actual_top_file,
            self.actual_forcefield_itp,
            self.actual_nonbonded,
            *self.actual_mdp_files.values(),
        ]

        self.expected_command_dict = {
            "editconf": [
                "gmx",
                "editconf",
                "-f",
                "Nup49start.pdb",
                "-o",
                "Nup49startbox.pdb",
                "-c",
                "-pbc",
                "-bt",
                "cubic",
                "-box",
                "13",
                "13",
                "13",
                "-center",
                "6.5",
                "6.5",
                "6.5",
            ],
            "em_grompp": [
                "gmx",
                "grompp",
                "-f",
                self.protein_dict["mdp_files"]["EM"],
                "-c",
                "Nup49startbox.pdb",
                "-p",
                "nup49chain.top",
                "-n",
                "Nup49start.ndx",
                "-o",
                "Nup49start_EM.tpr",
                "-maxwarn",
                "4",
                "-po",
                "Nup49start_EM.mdp",
            ],
            "em_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "Nup49start_EM.tpr",
                "-o",
                "Nup49start_EM.trr",
                "-c",
                "Nup49start_EM.pdb",
                "-g",
                "Nup49start_EM.log",
                "-e",
                "Nup49start_EM.edr",
                "-cpo",
                "Nup49start_EM.cpt",
                "-cpi",
                "Nup49start_EM.cpt",
                "-table",
                self.protein_dict["nonbonded_potential_file"],
                "-tableb",
                *self.protein_dict["bonded_potential_files"],
                "-maxh",
                "0.5",
            ],
            "eq_grompp": [
                "gmx",
                "grompp",
                "-f",
                self.protein_dict["mdp_files"]["EQ"],
                "-c",
                "Nup49start_EM.pdb",
                "-p",
                "nup49chain.top",
                "-n",
                "Nup49start.ndx",
                "-o",
                "Nup49start_EQ.tpr",
                "-maxwarn",
                "4",
                "-po",
                "Nup49start_EQ.mdp",
            ],
            "eq_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "Nup49start_EQ.tpr",
                "-o",
                "Nup49start_EQ.trr",
                "-c",
                "Nup49start_EQ.pdb",
                "-g",
                "Nup49start_EQ.log",
                "-e",
                "Nup49start_EQ.edr",
                "-cpo",
                "Nup49start_EQ.cpt",
                "-cpi",
                "Nup49start_EQ.cpt",
                "-table",
                self.protein_dict["nonbonded_potential_file"],
                "-tableb",
                *self.protein_dict["bonded_potential_files"],
                "-maxh",
                "0.5",
            ],
            "md_grompp": [
                "gmx",
                "grompp",
                "-f",
                self.protein_dict["mdp_files"]["MD"],
                "-c",
                "Nup49start_EQ.pdb",
                "-p",
                "nup49chain.top",
                "-n",
                "Nup49start.ndx",
                "-o",
                "Nup49start_MD.tpr",
                "-maxwarn",
                "4",
                "-po",
                "Nup49start_MD.mdp",
            ],
            "md_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "Nup49start_MD.tpr",
                "-o",
                "Nup49start_MD.trr",
                "-c",
                "Nup49start_MD.pdb",
                "-g",
                "Nup49start_MD.log",
                "-e",
                "Nup49start_MD.edr",
                "-cpo",
                "Nup49start_MD.cpt",
                "-cpi",
                "Nup49start_MD.cpt",
                "-table",
                self.protein_dict["nonbonded_potential_file"],
                "-tableb",
                *self.protein_dict["bonded_potential_files"],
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

    def test_create_full_commands_from_input_structure(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_dict = singlemolrunner.create_full_commands_from_input_structure(
            self.example_file,
            "AAstring",
            top_filename=self.actual_top_file,
            mdpfiles=self.actual_mdp_files,
        )
        self.assertDictEqual(self.expected_command_dict, actual_dict)

    def test_create_system_from_json_file(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        filename_data = singlemolrunner.create_system_from_json_file(
            self.json_filename, top_filename="nup49chain.top"
        )
        expected_keys = [
            "bonded_potential_files",
            "mdp_files",
            "nonbonded_potential_file",
            "system",
            "system_inf_files",
        ]
        self.assertListEqual(expected_keys, sorted(filename_data.keys()))

        self.assertIsInstance(filename_data["nonbonded_potential_file"], str)
        self.assertEqual(18, len(filename_data["bonded_potential_files"]))
        self.assertIsInstance(filename_data["mdp_files"], dict)

        actual_protein_data = filename_data["system_inf_files"]
        for file_type, actual_filename in actual_protein_data.items():
            with self.subTest(filetype=file_type):
                if file_type == "itpfiles":
                    for index, actual_file in enumerate(actual_filename):
                        with open(
                            self.expected_protein_files[file_type][index], "r"
                        ) as exp_file:
                            expected_contents = exp_file.read()
                            with open(actual_file, "r") as act_file:
                                actual_contents = act_file.read()
                                self.assertMultiLineEqual(
                                    expected_contents, actual_contents
                                )

                else:
                    with open(self.expected_protein_files[file_type], "r") as exp_file:
                        expected_contents = exp_file.read()
                        with open(actual_filename, "r") as act_file:
                            actual_contents = act_file.read()
                            self.assertMultiLineEqual(
                                expected_contents, actual_contents
                            )

        with open(self.actual_nonbonded, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_nonbonded, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_full_gromacs_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_dict = singlemolrunner.create_full_gromacs_commands(self.protein_dict)
        self.assertDictEqual(self.expected_command_dict, actual_dict)

    def test_create_edit_conf_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["editconf"]
        actual_commands = singlemolrunner.create_edit_conf_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_em_grompp_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["em_grompp"]
        actual_commands = singlemolrunner.create_em_grompp_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_em_mdrun_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["em_mdrun"]
        actual_commands = singlemolrunner.create_em_mdrun_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_eq_grompp_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["eq_grompp"]
        actual_commands = singlemolrunner.create_eq_grompp_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_eq_mdrun_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["eq_mdrun"]
        actual_commands = singlemolrunner.create_eq_mdrun_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_md_grompp_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["md_grompp"]
        actual_commands = singlemolrunner.create_md_grompp_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_md_mdrun_commands(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_commands = self.expected_command_dict["md_mdrun"]
        actual_commands = singlemolrunner.create_md_mdrun_commands(self.protein_dict)
        self.assertListEqual(expected_commands, actual_commands)

    def test_create_new_filename(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        expected_filename = "Nup49startbox.pdb"
        actual_filename = singlemolrunner.create_new_filename(
            "Nup49start.pdb", ".pdb", "box.pdb"
        )
        self.assertEqual(expected_filename, actual_filename)
