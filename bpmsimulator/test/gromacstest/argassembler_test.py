# -*- coding: utf-8 -*-
"""
Script containing argassembler test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.gromacs.argassembler as argassembler

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ArgAssemblerTestCase(unittest.TestCase):
    """Test case for argument assember"""

    def test_generate_edit_conf_args(self):
        """Test expected information is generated

        Returns
        -------
        None.

        """
        expected_args = [
            "gmx",
            "editconf",
            "-f",
            "Nup49_lowcharge.pdb",
            "-o",
            "Nup49_lowchargebox.pdb",
            "-c",
            "-pbc",
            "-bt",
            "cubic",
            "-box",
            "33",
            "33",
            "33",
            "-center",
            "16.5",
            "16.5",
            "16.5",
        ]
        actual_args = argassembler.generate_edit_conf_args(
            input_pdb="Nup49_lowcharge.pdb",
            output_pdb="Nup49_lowchargebox.pdb",
            boxsize=33,
            center=16.5,
        )
        self.assertListEqual(expected_args, actual_args)
        expected_custom_box_args = [
            "gmx",
            "editconf",
            "-f",
            "Nup49_lowcharge.pdb",
            "-o",
            "Nup49_lowchargebox.pdb",
            "-c",
            "-pbc",
            "-bt",
            "cubic",
            "-box",
            "30.0",
            "32.0",
            "33.0",
            "-center",
            "15.0",
            "16.0",
            "16.5",
        ]
        actual_custom_args = argassembler.generate_edit_conf_args(
            input_pdb="Nup49_lowcharge.pdb",
            output_pdb="Nup49_lowchargebox.pdb",
            boxsize=np.array([30.0, 32.0, 33.0]),
            center=np.array([15.0, 16.0, 16.5]),
        )
        self.assertListEqual(expected_custom_box_args, actual_custom_args)

    def test_generate_trjconv_args(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_args = [
            "gmx",
            "trjconv",
            "-f",
            "Nup49_lowcharge.pdb",
            "-s",
            "Nup49_lowcharge.tpr",
            "-o",
            "Nup49_lowchargebox.pdb",
            "-pbc",
            "whole",
            "<<EOF\n 0\nEOF",
        ]
        actual_args = argassembler.generate_trjconv_args(
            input_pdb="Nup49_lowcharge.pdb",
            output_pdb="Nup49_lowchargebox.pdb",
            tpr="Nup49_lowcharge.tpr",
        )
        self.assertListEqual(expected_args, actual_args)

    def test_generate_grompp_args(self):
        """Test expected information is generated

        Returns
        -------
        None.

        """
        expected_args = [
            "gmx",
            "grompp",
            "-f",
            "test.mdp",
            "-c",
            "Nup49_lowchargebox.pdb",
            "-p",
            "nup49chain.top",
            "-n",
            "Nup49_lowcharge.ndx",
            "-o",
            "Nup49_lowcharge_EM.tpr",
            "-maxwarn",
            "4",
            "-po",
            "Nup49_lowcharge_EM.mdp",
        ]
        actual_args = argassembler.generate_grompp_args(
            pdb="Nup49_lowchargebox.pdb",
            mdp="test.mdp",
            top="nup49chain.top",
            ndx="Nup49_lowcharge.ndx",
            tpr_out="Nup49_lowcharge_EM.tpr",
            mdout="Nup49_lowcharge_EM.mdp",
        )
        self.assertListEqual(expected_args, actual_args)

    def test_generate_mdrun_args(self):
        """Test expected information is generated

        Returns
        -------
        None.

        """
        expected_args = [
            "gmx",
            "mdrun",
            "-s",
            "Nup49_lowcharge_EM.tpr",
            "-o",
            "Nup49_lowcharge_EM.trr",
            "-c",
            "Nup49_lowcharge_EM.pdb",
            "-g",
            "Nup49_lowcharge_EM.log",
            "-e",
            "Nup49_lowcharge_EM.edr",
            "-cpo",
            "Nup49_lowcharge_EM.cpt",
            "-cpi",
            "Nup49_lowcharge_EM.cpt",
            "-table",
            "table.xvg",
        ]
        actual_args = argassembler.generate_mdrun_args(
            "gmx",
            tpr="Nup49_lowcharge_EM.tpr",
            trr="Nup49_lowcharge_EM.trr",
            pdb="Nup49_lowcharge_EM.pdb",
            log="Nup49_lowcharge_EM.log",
            edr="Nup49_lowcharge_EM.edr",
            cpt_file="Nup49_lowcharge_EM.cpt",
            nonbonded_potential_file="table.xvg",
        )
        self.assertListEqual(expected_args, actual_args)
    def test_generate_mdrun_args_threadset(self):
        """Test expected information is generated

        Returns
        -------
        None.

        """
        expected_args = [
            "mpirun",
            "-np",
            "1",
            "gmx_mpi",
            "mdrun",
            "-nt",
            "1",
            "-s",
            "Nup49_lowcharge_EM.tpr",
            "-o",
            "Nup49_lowcharge_EM.trr",
            "-c",
            "Nup49_lowcharge_EM.pdb",
            "-g",
            "Nup49_lowcharge_EM.log",
            "-e",
            "Nup49_lowcharge_EM.edr",
            "-cpo",
            "Nup49_lowcharge_EM.cpt",
            "-cpi",
            "Nup49_lowcharge_EM.cpt",
            "-table",
            "table.xvg",
        ]
        actual_args = argassembler.generate_mdrun_args(
            ["mpirun","gmx_mpi"],
            tpr="Nup49_lowcharge_EM.tpr",
            trr="Nup49_lowcharge_EM.trr",
            pdb="Nup49_lowcharge_EM.pdb",
            log="Nup49_lowcharge_EM.log",
            edr="Nup49_lowcharge_EM.edr",
            cpt_file="Nup49_lowcharge_EM.cpt",
            nonbonded_potential_file="table.xvg",
            threadset=True,
            nthreads=1
        )
        self.assertListEqual(expected_args, actual_args)
