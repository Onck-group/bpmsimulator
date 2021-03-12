# -*- coding: utf-8 -*-
"""
Script for running GROMACS calculations.

Acts as further abstraction layer to make python script writing more generic,
and allows processing to be more complex.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.utils.systemcaller as systemcaller
from subprocess import CalledProcessError
import bpmsimulator.gromacs.singlemolrunner as singlemolrunner
import bpmsimulator.gromacs.mdpfilemaker as mdpfilemaker

logging.basicConfig()
#LOGGER for debugging operations
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing simulation
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)


def run_simulation(sim_type, INPUT_FILENAME, INPUT_TYPE,
                         top_filename, gmx_call,
                         ion_conc, temperature,
                         **kwargs):
    ""
    mdpfiles = process_mdp_data(sim_type, INPUT_TYPE, **kwargs)
    
    if mdpfiles is not None:
        kwargs["mdpfiles"] = mdpfiles
    gromacs_calls = create_gromacs_calls(sim_type, INPUT_FILENAME, INPUT_TYPE, 
                                         top_filename, gmx_call, 
                                         ion_conc, temperature, **kwargs)
    return run_simulation_commands(sim_type, gromacs_calls)
    

def process_mdp_data(sim_type, input_type, **kwargs):
    ""
    if "mdpfiles" in kwargs.keys():
        STATUS_LOGGER.info("MDP file have been specified")
        return kwargs["mdpfiles"]
    elif "mdpsettings" in kwargs.keys():
        #TODO logic
        STATUS_LOGGER.info("No MDP files set. Custom settings dictionary detected. Generating MDP files")
        return create_mdp_files(sim_type, kwargs.get("mdpsettings"))
    else:
        STATUS_LOGGER.info("No MDP files or settings specified- default MDP for molecule/simulation type to be used")
        return None

def create_mdp_files(sim_type, mdpsettings):
    ""
    if sim_type == "singlemol":
        return create_single_mol_mdp_files(mdpsettings)
    else:
        return None
    

def create_single_mol_mdp_files(mdpsettings):
    ""
    em_file = mdpfilemaker.create_energyminisation_mdp_file("EM_chain.mdp", **mdpsettings.get("EM", {}))
    eq_file = mdpfilemaker.create_equilibration_mdp_file("EQ_chain.mdp", **mdpsettings.get("EQ", {}))
    md_file = mdpfilemaker.create_mdproduction_mdp_file("MD_chain.mdp", **mdpsettings.get("MD", {}))
    
    return {"EM":em_file, 
            "EQ":eq_file, 
            "MD":md_file
                }

def create_gromacs_calls(sim_type, INPUT_FILENAME, INPUT_TYPE,
                         top_filename, gmx_call,
                         ion_conc, temperature,
                         **kwargs):
    
    gromacs_calls = {}
    if sim_type == "singlemol":
        gromacs_calls = singlemolrunner.create_full_commands_from_input_structure(INPUT_FILENAME,
                                                                          INPUT_TYPE,
                                                                          top_filename=top_filename,
                                                                          gmx_call=gmx_call,
                                                                          ion_conc=ion_conc,
                                                                          temperature=temperature,
                                                                          **kwargs)

    STATUS_LOGGER.info("GROMACS calls:")
    STATUS_LOGGER.info(gromacs_calls)
    return gromacs_calls

def run_simulation_commands(sim_type, gromacs_calls):
    ""
    if sim_type == "singlemol":
        run_single_mol_simulation(gromacs_calls)

def run_single_mol_simulation(GROMACS_CALLS):
    """Run GROMACS single molecule protocol.
    

    Parameters
    ----------
    GROMACS_CALLS : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    
    try:
        STATUS_LOGGER.info("Setup complete, starting calculations")
        editconf_call = systemcaller.call_program(GROMACS_CALLS["editconf"])
        STATUS_LOGGER.info("Completed editconf step errors:\\n%s", editconf_call.stderr.decode("UTF-8"))
        STATUS_LOGGER.info("Completed editconf step:\\n%s", editconf_call.stdout.decode("UTF-8"))
        em_grompp_call = systemcaller.call_program(GROMACS_CALLS["em_grompp"])
        STATUS_LOGGER.info("Completed EM GROMPP step errors:\\n%s", em_grompp_call.stderr.decode("UTF-8"))
        STATUS_LOGGER.info("Completed EM GROMPP step:\\n%s", em_grompp_call.stdout.decode("UTF-8"))
        em_mdrun_call = systemcaller.call_program(GROMACS_CALLS["em_mdrun"])
        STATUS_LOGGER.info("Completed EM MDRUN step errors:\\n%s", em_mdrun_call.stderr.decode("UTF-8"))
        STATUS_LOGGER.info("Completed EM MDRUN step:\\n%s", em_mdrun_call.stdout.decode("UTF-8"))
        eq_grompp_call = systemcaller.call_program(GROMACS_CALLS["eq_grompp"])
        STATUS_LOGGER.info("Completed EQ GROMPP step errors:\\n%s", eq_grompp_call.stderr.decode("UTF-8"))
        STATUS_LOGGER.info("Completed EQ GROMPP step:\\n%s", eq_grompp_call.stdout.decode("UTF-8"))
        eq_mdrun_call = systemcaller.call_program(GROMACS_CALLS["eq_mdrun"])
        STATUS_LOGGER.info("Completed EQ MDRUN step errors:\\n%s", eq_mdrun_call.stderr.decode("UTF-8"))
        STATUS_LOGGER.info("Completed EQ MDRUN step:\\n%s", eq_mdrun_call.stdout.decode("UTF-8"))
        md_grompp_call = systemcaller.call_program(GROMACS_CALLS["md_grompp"])
        STATUS_LOGGER.info("Completed MD GROMPP step errors:\\n%s", md_grompp_call.stderr.decode("UTF-8"))
        STATUS_LOGGER.info("Completed MD GROMPP step:\\n%s", md_grompp_call.stdout.decode("UTF-8"))
        md_mdrun_call = systemcaller.call_program(GROMACS_CALLS["md_mdrun"])
        STATUS_LOGGER.info("Completed MD MDRUN step errors:\\n%s", md_mdrun_call.stderr.decode("UTF-8"))
        STATUS_LOGGER.info("Completed MD MDRUN step:\\n%s", md_mdrun_call.stdout.decode("UTF-8"))
    except CalledProcessError as err:
        STATUS_LOGGER.error("Error when running command, Calculation stopped.")
        STATUS_LOGGER.info("Error: %s", err)
        return 1
    finally:
        STATUS_LOGGER.info("Process exit")
        return 0