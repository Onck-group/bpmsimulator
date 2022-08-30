# -*- coding: utf-8 -*-
"""
Script containing mdpfile writer test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import bpmsimulator.gromacs.mdpfilewriter as mdpfilewriter
import bpmsimulator.information.gromacsdefaults as gromacsdefaults

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class MDPFileWriterTestCase(unittest.TestCase):
    """MDP file writer test case."""

    def setUp(self):
        """Set up before tests

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_em_file = (
            (parent_directory / "resources/expected_em.mdp").absolute().as_posix()
        )
        self.expected_eq_file = (
            (parent_directory / "resources/expected_eq.mdp").absolute().as_posix()
        )
        self.expected_md_file = (
            (parent_directory / "resources/expected_md.mdp").absolute().as_posix()
        )
        self.output_filename = "output.mdp"

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.output_filename):
            os.remove(self.output_filename)

    def test_create_energyminisation_mdp_file(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        actual_file = mdpfilewriter.create_energyminisation_mdp_file(
            self.output_filename, **gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS
        )
        with open(self.expected_em_file, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(self.output_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_equilibration_mdp_file(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        actual_file = mdpfilewriter.create_equilibration_mdp_file(
            self.output_filename, **gromacsdefaults.EQUILBRATION_DEFAULTS
        )
        with open(self.expected_eq_file, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(self.output_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_mdproduction_mdp_file(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        actual_file = mdpfilewriter.create_mdproduction_mdp_file(
            self.output_filename, **gromacsdefaults.PRODUCTION_DEFAULTS
        )
        with open(self.expected_md_file, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(self.output_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_energyminisation_mdp_contents(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        actual_contents = mdpfilewriter.create_energyminisation_mdp_contents(
            **gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS
        )
        with open(self.expected_em_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_equilibration_mdp_contents(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        actual_contents = mdpfilewriter.create_equilibration_mdp_contents(
            **gromacsdefaults.EQUILBRATION_DEFAULTS
        )
        with open(self.expected_eq_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_mdproduction_mdp_contents(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        actual_contents = mdpfilewriter.create_mdproduction_mdp_contents(
            **gromacsdefaults.PRODUCTION_DEFAULTS
        )
        with open(self.expected_md_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_simulation_control_section(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_contents = """; RUN CONTROL PARAMETERS
integrator          = steep
emtol               = 1
emstep              = 0.002
dt                  = 0.02 ; ps !
nsteps              = 500000 ; total 0.1 ns.
comm_mode = Linear
nstcomm             = 1

; OUTPUT CONTROL OPTIONS
; Output frequency for coords (x), velocities (v) and forces (f)
nstxout             = 200     ; collect data every 1 ps
nstvout             = 0
nstfout             = 0
"""
        LOGGER.debug(f"input kwargs: {gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS}")
        actual_contents = mdpfilewriter.generate_simulation_control_section(
            **gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS
        )
        self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_forces_section(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_contents = """
; NEIGHBORSEARCHING PARAMETERS
cutoff-scheme = group
; nblist update frequency
nstlist             = 15
; ns algorithm (simple or grid)
ns_type             = grid
; Periodic boundary conditions: xyz (default), no (vacuum)
; or full (infinite systems only)
pbc                 = xyz
; nblist cut-off
rlist               = 2.5

; OPTIONS FOR ELECTROSTATICS AND VDW
; Method for doing electrostatics
coulombtype         = User
rcoulomb            = 2.5
; Relative dielectric constant for the medium and the reaction field
epsilon_r           = 80
; Method for doing Van der Waals
vdw-type            = User
; cut-off lengths
rvdw                = 2.5
; table-extension
table-extension     = 3
"""
        LOGGER.debug(f"input kwargs: {gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS}")
        actual_contents = mdpfilewriter.generate_forces_section(
            **gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS
        )
        self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_generate_integrator_section(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_contents = """
; LANGEVIN DYNAMICS OPTIONS
; Friction coefficient (amu/ps) and random seed, If zero =amu/tau_t
ld-seed                  = -1

; OPTIONS FOR WEAK COUPLING ALGORITHMS
; Temperature coupling
Tcoupl                = nose-hoover
; Groups to couple separately

tc-grps               = SYSTEM
tau_t                 = 10
ref_t                 = 300


; GENERATE VELOCITIES FOR STARTUP RUN
gen_vel             = yes
gen_temp            = 300
gen_seed            = -1
"""
        actual_contents = mdpfilewriter.generate_integrator_section(
            **gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS
        )
        self.assertMultiLineEqual(expected_contents, actual_contents)
