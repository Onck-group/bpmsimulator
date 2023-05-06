# -*- coding: utf-8 -*-
"""
Script for generating input commands for running a contact lifetime simulation.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from bpmsimulator.gromacs import argassembler

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_full_gromacs_commands(original_commands, original_sim_type, **kwargs):
    """"""

    return {
        "lifetime_trjconv": create_lifetime_trjconv(
            original_commands, original_sim_type, **kwargs
        ),
        "lifetime_grompp": create_grompp_lifetime_prod(
            original_commands, original_sim_type, **kwargs
        ),
        "lifetime_mdrun": create_mdrun_lifetime_prod(
            original_commands, original_sim_type, **kwargs
        ),
    }


def create_lifetime_trjconv(original_commands, original_sim_type, **kwargs):
    """"""
    if original_sim_type == "singlemol":
        original_suffix = "MD"
        old_commands = original_commands["md_mdrun"]
    else:

        original_suffix = "largeEQ"
        old_commands = original_commands["large_EQ_mdrun"]

    for command in old_commands:
        if ".pdb" in command:
            input_pdb = command
        if ".tpr" in command:
            tpr = command
    output_pdb = input_pdb.replace(
        f"{original_suffix}.pdb", f"{original_suffix}whole.pdb"
    )

    return argassembler.generate_trjconv_args(
        input_pdb=input_pdb, output_pdb=output_pdb, tpr=tpr, centersystem=True
    )


def create_grompp_lifetime_prod(original_commands, original_sim_type, **kwargs):
    """"""
    if original_sim_type == "singlemol":
        original_suffix = "MD"
        previous_step_suffix = "EQ"
        old_commands = original_commands["md_grompp"]
    else:
        original_suffix = "largeEQ"
        previous_step_suffix = "largeEM"
        old_commands = original_commands["large_EQ_grompp"]

    new_commands = []
    for command in old_commands:
        if command.endswith(".mdp") and command in ["MD_chain.mdp", "large_EQ.mdp"]:
            updated_command = "lifetime_prod.mdp"
        elif command.endswith(".pdb"):
            updated_command = command.replace(
                previous_step_suffix, f"{original_suffix}whole"
            )
        else:
            updated_command = command.replace(original_suffix, "lifetime")

        new_commands.append(updated_command)
    return new_commands


def create_mdrun_lifetime_prod(original_commands, original_sim_type, **kwargs):
    """"""
    if original_sim_type == "singlemol":
        original_suffix = "MD"
        old_commands = original_commands["md_mdrun"]
    else:
        original_suffix = "largeEQ"
        old_commands = original_commands["large_EQ_mdrun"]
    new_commands = [
        command.replace(original_suffix, "lifetime") for command in old_commands
    ]
    return new_commands
