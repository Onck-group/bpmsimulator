# -*- coding: utf-8 -*-
"""
Script containing test case for reading json input files.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import os
import pathlib
import unittest
from bpmsimulator.io import jsonwriter
from bpmsimulator.io import jsoninputreader

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class JSONWriterTestCase(unittest.TestCase):
    """Test case for jsoninputreader module methods."""

    def setUp(self):
        """Set up before test.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_json = (
            (parent_directory / "resources/jsonexamples/singlemolcommands.json")
            .absolute()
            .as_posix()
        )
        self.actual_json = "commands.json"
        self.contents = {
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

    def tearDown(self):
        """File clean up.

        Returns
        -------
        None.

        """
        if pathlib.Path(self.actual_json).is_file():
            os.remove(self.actual_json)

    def test_write_json_file(self):
        """Test expected file is written.

        Returns
        -------
        None.

        """
        jsonwriter.write_json_file(self.contents, self.actual_json)
        json_contents = jsoninputreader.read_json_file(self.actual_json)
        self.assertDictEqual(self.contents, json_contents)
