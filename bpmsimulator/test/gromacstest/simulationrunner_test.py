# -*- coding: utf-8 -*-
"""
Script containing simulationrunner test case.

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
import bpmsimulator.multimolecule.llpssystemassembler as llpsassember
import bpmsimulator.gromacs.dropletrunner as dropletrunner
import bpmsimulator.gromacs.simulationrunner as simulationrunner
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
LOGGER.setLevel(logging.DEBUG)


class SimulationRunnerTestCase(unittest.TestCase):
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
        self.example_single_mol_json_file = (
            (parent_directory / "resources/jsonexamples/singlemolsystem.json")
            .absolute()
            .as_posix()
        )
        self.example_json_file = (
            (parent_directory / "resources/jsonexamples/multimoleculesystem.json")
            .absolute()
            .as_posix()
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
            (parent_directory / "resources/onebpa/1bpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_top = (
            (parent_directory / "resources/onebpa/Nup49start.top").absolute().as_posix()
        )
        self.actual_forcefield_itp = "forcefield.itp"
        self.expected_protein_files = {
            "itp": self.expected_itp,
            "ndx": self.expected_ndx,
            "pdb": self.expected_pdb,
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
            self.example_single_mol_json_file,
            self.potentials,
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
        self.expected_multi_pdb = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_multi_itp = (
            (parent_directory / "resources/onebpa/Nup49start.itp").absolute().as_posix()
        )
        self.expected_multi_ndx = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.ndx")
            .absolute()
            .as_posix()
        )
        self.expected_forcefield_itp = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_multi_top = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.top")
            .absolute()
            .as_posix()
        )
        self.expected_nonbonded = (
            (parent_directory / "resources/onebpa/onebpanonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_multi_forcefield_itp = "forcefield.itp"
        self.actual_multi_nonbonded = "nonbondedtable.xvg"
        self.expected_protein_files = {
            "itpfiles": [self.expected_forcefield_itp, self.expected_multi_itp],
            "ndx": self.expected_multi_ndx,
            "pdb": self.expected_multi_pdb,
            "top": self.expected_multi_top,
        }
        self.actual_multi_pdb = "multimolsystem.pdb"
        self.actual_multi_itp = "Nup49start.itp"
        self.actual_multi_ndx = "system.ndx"
        self.actual_multi_top_file = "multimolsystem.top"

        self.multi_mdp_files = {
            "small_EM": "small_EM.mdp",
            "small_EQ": "small_EQ.mdp",
            "small_EQ_NPT": "small_EQ_NPT.mdp",
            "large_EM": "large_EM.mdp",
            "large_EQ": "large_EQ.mdp",
        }
        self.nonpt_mdp_files = {
            "small_EM": "small_EM.mdp",
            "small_EQ": "small_EQ.mdp",
            "small_EQ_NPT": "small_EQ_NPT.mdp",
            "large_EM": "large_EM.mdp",
            "large_EQ": "large_EQ.mdp",
        }
        self.slab_mdp_files = {
            "small_EM": "small_EM.mdp",
            "small_EQ": "small_EQ.mdp",
            "small_EQ_NPT": "small_NPT.mdp",
            "large_EM": "large_EM.mdp",
            "large_EQ": "large_EQ.mdp",
        }
        self.produced_multi_files = [
            self.actual_multi_pdb,
            self.actual_multi_itp,
            self.actual_multi_ndx,
            self.actual_multi_top_file,
            self.actual_forcefield_itp,
            self.actual_multi_nonbonded,
            "nonbondedtable_RK_FYW.xvg",
            "traj.dcd",
            *self.multi_mdp_files.values(),
            *self.slab_mdp_files.values(),
        ]

        self.system_data = llpsassember.create_multimolecule_gromacs_data(
            self.example_json_file,
            copy.deepcopy(self.potentials),
            mdpfiles=self.multi_mdp_files,
        )

        self.droplet_command_dict = {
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
        self.droplet_nonpt_command_dict = {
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
            "trjconv": [
                "gmx",
                "trjconv",
                "-f",
                "multimolsystem_smallEQ.pdb",
                "-s",
                "multimolsystem_smallEQ.tpr",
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
                'multimolsystem_smallEQ.tpr',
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
        self.slab_command_dict = {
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
                "triclinic",
                "-box",
                "10.0",
                "10.0",
                "10.187268960314261",
                "-center",
                "5.0",
                "5.0",
                "5.093634480157131",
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
            "small_NPT_grompp": [
                "gmx",
                "grompp",
                "-f",
                "small_NPT.mdp",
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
            "small_NPT_mdrun": [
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
                'multimolsystem_smallEQ.tpr',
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
                "triclinic",
                "-box",
                "10.0",
                "10.0",
                "100.0",
                "-center",
                "5.0",
                "5.0",
                "50.0",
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

        self.video_mdp_files = {"video_prod": "video_prod.mdp"}
        self.expected_video_command_dict = {
            "video_trjconv": [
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
            "video_grompp": [
                "gmx",
                "grompp",
                "-f",
                "video_prod.mdp",
                "-c",
                "multimolsystem_largeEQwhole.pdb",
                "-p",
                "multimolsystem.top",
                "-n",
                "system.ndx",
                "-o",
                "multimolsystem_video.tpr",
                "-maxwarn",
                "4",
                "-po",
                "multimolsystem_video.mdp",
            ],
            "video_mdrun": [
                "gmx",
                "mdrun",
                "-s",
                "multimolsystem_video.tpr",
                "-o",
                "multimolsystem_video.trr",
                "-c",
                "multimolsystem_video.pdb",
                "-g",
                "multimolsystem_video.log",
                "-e",
                "multimolsystem_video.edr",
                "-cpo",
                "multimolsystem_video.cpt",
                "-cpi",
                "multimolsystem_video.cpt",
                "-table",
                "nonbondedtable.xvg",
                "-tableb",
                "bondedtable.xvg",
            ],
        }
        self.lifetime_mdp_files = {"video_prod": "video_prod.mdp"}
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
        self.original_command_json = (
            (parent_directory / "resources/jsonexamples/multimolcommands.json")
            .absolute()
            .as_posix()
        )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        for filename in self.produced_files:
            if os.path.isfile(filename):
                os.remove(filename)
        for filename in self.produced_multi_files:
            if os.path.isfile(filename):
                os.remove(filename)
        if os.path.isfile("simulation_commands.json"):
            os.remove("simulation_commands.json")

    @patch("bpmsimulator.utils.systemcaller.call_program", autospec=True)
    def test_run_simulation_commands_singlemol(self, mock_call_program):
        """Test expected system calls for simulation run.

        Returns
        -------
        None.

        """
        simulationrunner.run_simulation_commands("singlemol", self.expected_command_dict, ref_time=0.0)
        LOGGER.debug(f"{mock_call_program.call_args}")
        for value in self.expected_command_dict.values():
            mock_call_program.assert_any_call(value)

    @patch("bpmsimulator.utils.systemcaller.call_program", autospec=True)
    def test_run_simulation_commands_slab(self, mock_call_program):
        """Test expected system calls for simulation run.

        Returns
        -------
        None.

        """
        simulationrunner.run_simulation_commands("slab", self.slab_command_dict, ref_time=0.0)
        LOGGER.debug(f"{mock_call_program.call_args_list}")
        for call_type, value in self.slab_command_dict.items():
            if call_type =="trjconv" or call_type == "trjconv_cluster":
                mock_call_program.assert_any_call(" ".join(value), shell=True)
            else:
                mock_call_program.assert_any_call(value)

    @patch("bpmsimulator.utils.systemcaller.call_program", autospec=True)
    def test_run_simulation_commands_droplet(self, mock_call_program):
        """Test expected system calls for simulation run.

        Returns
        -------
        None.

        """
        simulationrunner.run_simulation_commands("droplet", self.droplet_command_dict, ref_time=0.0)
        LOGGER.debug(f"{mock_call_program.call_args_list}")
        for call_type, value in self.droplet_command_dict.items():
            if call_type =="trjconv" or call_type == "trjconv_cluster":
                mock_call_program.assert_any_call(" ".join(value), shell=True)
            else:
                mock_call_program.assert_any_call(value)
    @patch("bpmsimulator.utils.systemcaller.call_program", autospec=True)
    def test_run_simulation_commands_nonpt_droplet(self, mock_call_program):
        """Test expected system calls for simulation run.

        Returns
        -------
        None.

        """
        simulationrunner.run_simulation_commands("droplet_no_npt", self.droplet_nonpt_command_dict, ref_time=0.0)
        LOGGER.debug(f"{mock_call_program.call_args_list}")
        for call_type, value in self.droplet_nonpt_command_dict.items():
            if call_type =="trjconv"  or call_type == "trjconv_cluster":
                mock_call_program.assert_any_call(" ".join(value), shell=True)
            else:
                mock_call_program.assert_any_call(value)
    @patch("bpmsimulator.utils.systemcaller.call_program", autospec=True)
    def test_run_simulation_commands_video(self, mock_call_program):
        """Test expected system calls for simulation run.

        Returns
        -------
        None.

        """
        simulationrunner.run_simulation_commands("video", self.expected_video_command_dict, ref_time=0.0)
        LOGGER.debug(f"{mock_call_program.call_args_list}")
        for call_type, value in self.expected_video_command_dict.items():
            if call_type =="video_trjconv":
                mock_call_program.assert_any_call(" ".join(value), shell=True)
            else:
                mock_call_program.assert_any_call(value)

    @patch("bpmsimulator.utils.systemcaller.call_program", autospec=True)
    def test_run_simulation_commands_lifetime(self, mock_call_program):
        """Test expected system calls for simulation run.

        Returns
        -------
        None.

        """
        simulationrunner.run_simulation_commands("lifetime", self.expected_lifetime_command_dict, ref_time=0.0)
        LOGGER.debug(f"{mock_call_program.call_args_list}")
        for call_type, value in self.expected_lifetime_command_dict.items():
            if call_type =="lifetime_trjconv":
                mock_call_program.assert_any_call(" ".join(value), shell=True)
            else:
                mock_call_program.assert_any_call(value)

    def test_create_full_commands_from_input_structure_single(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_dict = simulationrunner.create_gromacs_calls(
            "singlemol",
            self.example_single_mol_json_file,
            "JSON",
            top_filename=self.actual_top_file,
            gmx_call="gmx",
            ion_conc=150,
            temperature=300,
            mdpfiles=self.actual_mdp_files,
        )
        self.assertDictEqual(self.expected_command_dict, actual_dict)

    def test_create_full_commands_from_input_structure_droplet(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_droplet_dict = simulationrunner.create_gromacs_calls(
            "droplet",
            self.example_json_file,
            "JSON",
            top_filename=self.actual_multi_top_file,
            gmx_call="gmx",
            ion_conc=150,
            temperature=300,
            mdpfiles=self.multi_mdp_files,
        )
        self.assertDictEqual(self.droplet_command_dict, actual_droplet_dict)
    
    def test_create_full_commands_from_input_structure_nonpt_droplet(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_droplet_dict = simulationrunner.create_gromacs_calls(
            "droplet_no_npt",
            self.example_json_file,
            "JSON",
            top_filename=self.actual_multi_top_file,
            gmx_call="gmx",
            ion_conc=150,
            temperature=300,
            mdpfiles=self.multi_mdp_files,
        )
        self.assertDictEqual(self.droplet_nonpt_command_dict, actual_droplet_dict)

    def test_create_full_commands_from_input_structure_slab(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_slab_dict = simulationrunner.create_gromacs_calls(
            "slab",
            self.example_json_file,
            "JSON",
            top_filename=self.actual_multi_top_file,
            gmx_call="gmx",
            ion_conc=150,
            temperature=300,
            mdpfiles=self.slab_mdp_files,
            fixed_plane=True,
            plane_length=100.0,
        )
        self.assertDictEqual(self.slab_command_dict, actual_slab_dict)

    def test_create_full_commands_from_json_video(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_video_dict = simulationrunner.create_gromacs_calls(
            "video",
            "input.json",
            "JSON",
            top_filename=self.actual_multi_top_file,
            gmx_call="gmx",
            ion_conc=150,
            temperature=300,
            mdpfiles=self.video_mdp_files,
            command_json=self.original_command_json,
        )
        self.assertDictEqual(self.expected_video_command_dict, actual_video_dict)
