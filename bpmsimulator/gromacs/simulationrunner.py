# -*- coding: utf-8 -*-
"""
Script for running GROMACS calculations.

Acts as further abstraction layer to make python script writing more generic,
and allows processing to be more complex.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import copy
import time
import pathlib
import bpmsimulator.utils.systemcaller as systemcaller
from subprocess import CalledProcessError
import bpmsimulator.gromacs.singlemolrunner as singlemolrunner
import bpmsimulator.gromacs.dropletrunner as dropletrunner
import bpmsimulator.gromacs.slabrunner as slabrunner
import bpmsimulator.gromacs.mdpfilemaker as mdpfilemaker
import bpmsimulator.information.gromacsdefaults as gromacsdefaults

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
    """Run simulation based on given input information.

    Parameters
    ----------
    sim_type : str
        Simulation type.
    INPUT_FILENAME : str or dict
        Input filename for singlemol simulations, dict of components for droplet simulations.
    INPUT_TYPE : str
        type of moleucle input for singlemol simulations.
    top_filename : str
        top filename.
    gmx_call : str or list
        Command call for gromacs CLI for mdrun.
    ion_conc : float
        Ion concentration.
    temperature : float
        Temperature in Kelvin.
    **kwargs : dict
        extra optional parameters for detailing simulation details.

    Returns
    -------
    int
        0 on success, 1 on error, None if sim_type not recognised.

    """
    ref_time = time.perf_counter()
    STATUS_LOGGER.info(f"Reference time: {ref_time}")
    mdpfiles = process_mdp_data(sim_type, INPUT_TYPE, **kwargs)
    
    if mdpfiles is not None:
        kwargs["mdpfiles"] = mdpfiles
    gromacs_calls = create_gromacs_calls(sim_type, INPUT_FILENAME, INPUT_TYPE, 
                                         top_filename, gmx_call, 
                                         ion_conc, temperature, **kwargs)
    calc_set_time = time.perf_counter()
    STATUS_LOGGER.info(f"File set up duration: {calc_set_time-ref_time}")
    return run_simulation_commands(sim_type, gromacs_calls, ref_time=ref_time)
    

def process_mdp_data(sim_type, input_type, **kwargs):
    """

    Parameters
    ----------
    sim_type : str
        Simulation type.
    input_type : str
        single molecule structure input type.
    mdpsettings : dict, OPTIONAL
        Dictionary of settings for each MDP type. Only used value of kwargs.

    Returns
    -------
    dict
        MDP type:filename for single molecule simulations, or None if no values
        or settings are given.

    """
    if "mdpfiles" in kwargs.keys():
        STATUS_LOGGER.info("MDP file have been specified")
        return kwargs["mdpfiles"]
    elif "mdpsettings" in kwargs.keys() or kwargs.get("temperature", 300) != 300:
        #TODO logic
        STATUS_LOGGER.info("No MDP files set. Custom settings dictionary detected. Generating MDP files")
        if kwargs.get("protein_type", "1BPA") == "1BPAcatpi":
            cationpi = True
        else:
            cationpi = False
        
        return create_mdp_files(sim_type, kwargs.get("mdpsettings"), cationpi=cationpi, temperature=kwargs.get("temperature", 300))
    else:
        STATUS_LOGGER.info("No MDP files or settings specified- default MDP for molecule/simulation type to be used")
        return None

def create_mdp_files(sim_type, mdpsettings, cationpi=False, temperature=None):
    """Create MDP files based on sim_type using given settings

    Parameters
    ----------
    sim_type : str
        Simulation type.
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for single molecule simulations.

    """
    if sim_type == "singlemol":
        return create_single_mol_mdp_files(mdpsettings, cationpi=cationpi, temperature=temperature)
    elif sim_type == "droplet":
        return create_droplet_no_npt_mdp_files(mdpsettings, cationpi=cationpi, temperature=temperature)
    elif sim_type == "slab":
        return create_slab_mdp_files(mdpsettings, cationpi=cationpi, temperature=temperature)
    else:
        return None
    

def create_single_mol_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for single molecule simulations.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for single molecule simulations.

    """
    small_em = copy.deepcopy(gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS)
    small_em.update(mdpsettings.get("EM", {}))
    small_em.update({"ref_t": mdpsettings.get("EM", {}).get("ref_t",temperature)})
    em_file = mdpfilemaker.create_energyminisation_mdp_file("EM_chain.mdp", cationpi=cationpi, **small_em)
    small_eq = copy.deepcopy(gromacsdefaults.EQUILBRATION_DEFAULTS)
    small_eq.update(mdpsettings.get("EQ", {}))
    small_eq.update({"ref_t": mdpsettings.get("EQ", {}).get("ref_t",temperature)})
    eq_file = mdpfilemaker.create_equilibration_mdp_file("EQ_chain.mdp", cationpi=cationpi, **small_eq)
    md = copy.deepcopy(gromacsdefaults.PRODUCTION_DEFAULTS)
    md.update(mdpsettings.get("MD", {}))
    md.update({"ref_t": mdpsettings.get("MD", {}).get("ref_t",temperature)})
    md_file = mdpfilemaker.create_mdproduction_mdp_file("MD_chain.mdp", cationpi=cationpi, **md)
    
    return {"EM":em_file, 
            "EQ":eq_file, 
            "MD":md_file
                }

def create_droplet_no_npt_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for droplet simulations without NPT step.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for droplet simulations.

    """
    small_em = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_EM_DEFAULTS)
    small_em.update(mdpsettings.get("small_EM", {}))
    small_em.update({"ref_t": mdpsettings.get("small_EM", {}).get("ref_t",temperature)})
    small_eq = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_EQ_DEFAULTS)
    small_eq.update(mdpsettings.get("small_EQ", {}))
    small_eq.update({"ref_t": mdpsettings.get("small_EQ", {}).get("ref_t",temperature)})
    small_em_file = mdpfilemaker.create_energyminisation_mdp_file("small_EM.mdp", cationpi=cationpi, **small_em)
    small_eq_file = mdpfilemaker.create_equilibration_mdp_file("small_EQ.mdp", cationpi=cationpi, **small_eq)
    large_em = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EM_DEFAULTS)
    large_em.update(mdpsettings.get("large_EM", {}))
    large_em.update({"ref_t": mdpsettings.get("large_EM", {}).get("ref_t",temperature)})
    large_em_file = mdpfilemaker.create_energyminisation_mdp_file("large_EM.mdp", cationpi=cationpi, **large_em)
    large_eq = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EQ_DEFAULTS)
    large_eq.update(mdpsettings.get("large_EQ", {}))
    large_eq.update({"ref_t": mdpsettings.get("large_EQ", {}).get("ref_t",temperature)})
    large_eq_file = mdpfilemaker.create_equilibration_mdp_file("large_EQ.mdp", cationpi=cationpi, **large_eq)
    return {
        "small_EM": small_em_file,
        "small_EQ": small_eq_file,
        "large_EM": large_em_file,
        "large_EQ": large_eq_file,
        }

def create_droplet_with_npt_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for droplet simulations with NPT step.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for droplet simulations.

    """
    small_em = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_EM_DEFAULTS)
    small_em.update(mdpsettings.get("small_EM", {}))
    small_em.update({"ref_t": mdpsettings.get("small_EM", {}).get("ref_t",temperature)})
    small_eq = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_EQ_WITH_NPT_DEFAULTS)
    small_eq.update(mdpsettings.get("small_EQ", {}))
    small_eq.update({"ref_t": mdpsettings.get("small_EQ", {}).get("ref_t",temperature)})
    small_eq_npt = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_NPT_EQ_DEFAULTS)
    small_eq_npt.update(mdpsettings.get("small_EQ_NPT", {}))
    small_eq_npt.update({"ref_t": mdpsettings.get("small_EQ_NPT", {}).get("ref_t",temperature)})
    
    small_em_file = mdpfilemaker.create_energyminisation_mdp_file("small_EM.mdp", cationpi=cationpi, **small_em)
    small_eq_file = mdpfilemaker.create_equilibration_mdp_file("small_EQ.mdp", cationpi=cationpi, **small_eq)
    small_eq_npt_file = mdpfilemaker.create_equilibration_mdp_file("small_EQ_NPT.mdp", cationpi=cationpi, **small_eq_npt)
    large_em = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EM_DEFAULTS)
    large_em.update(mdpsettings.get("large_EM", {}))
    large_em.update({"ref_t": mdpsettings.get("large_EM", {}).get("ref_t",temperature)})
    large_em_file = mdpfilemaker.create_energyminisation_mdp_file("large_EM.mdp", cationpi=cationpi, **large_em)
    large_eq = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EQ_DEFAULTS)
    large_eq.update(mdpsettings.get("large_EQ", {}))
    large_eq.update({"ref_t": mdpsettings.get("large_EQ", {}).get("ref_t",temperature)})
    large_eq_file = mdpfilemaker.create_equilibration_mdp_file("large_EQ.mdp", cationpi=cationpi, **large_eq)
    return {
        "small_EM": small_em_file,
        "small_EQ": small_eq_file,
        "small_EQ_NPT": small_eq_npt_file,
        "large_EM": large_em_file,
        "large_EQ": large_eq_file,
        }

def create_slab_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for droplet simulations.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for droplet simulations.

    """
    small_em = copy.deepcopy(gromacsdefaults.SLAB_SMALL_EM_DEFAULTS)
    small_em.update(mdpsettings.get("small_EM", {}))
    small_em.update({"ref_t": mdpsettings.get("small_EM", {}).get("ref_t",temperature)})
    small_em_file = mdpfilemaker.create_energyminisation_mdp_file("small_EM.mdp", cationpi=cationpi, **small_em)
    small_eq = copy.deepcopy(gromacsdefaults.SLAB_SMALL_EQ_DEFAULTS)
    small_eq.update(mdpsettings.get("small_EQ", {}))
    small_eq.update({"ref_t": mdpsettings.get("small_EQ", {}).get("ref_t",temperature)})
    small_eq_file = mdpfilemaker.create_equilibration_mdp_file("small_EQ.mdp", cationpi=cationpi, **small_eq)
    small_eq_npt = copy.deepcopy(gromacsdefaults.SLAB_SMALL_NPT_DEFAULTS)
    small_eq_npt.update(mdpsettings.get("small_EQ_NPT", {}))
    small_eq_npt.update({"ref_t": mdpsettings.get("small_EQ_NPT", {}).get("ref_t",temperature)})
    small_eq_npt_file = mdpfilemaker.create_equilibration_mdp_file("small_EQ_NPT.mdp", cationpi=cationpi, **small_eq_npt, pressure=True)
    large_em = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EM_DEFAULTS)
    large_em.update(mdpsettings.get("large_EM", {}))
    large_em.update({"ref_t": mdpsettings.get("large_EM", {}).get("ref_t",temperature)})
    large_em_file = mdpfilemaker.create_energyminisation_mdp_file("large_EM.mdp", cationpi=cationpi, **large_em)
    large_eq = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EQ_DEFAULTS)
    large_eq.update(mdpsettings.get("large_EQ", {}))
    large_eq.update({"ref_t": mdpsettings.get("large_EQ", {}).get("ref_t",temperature)})
    large_eq_file = mdpfilemaker.create_equilibration_mdp_file("large_EQ.mdp", cationpi=cationpi, **large_eq)
    return {
        "small_EM": small_em_file,
        "small_EQ": small_eq_file,
        "small_EQ_NPT": small_eq_npt_file,
        "large_EM": large_em_file,
        "large_EQ": large_eq_file,
        }
    

def create_gromacs_calls(sim_type, INPUT_FILENAME, INPUT_TYPE,
                         top_filename, gmx_call,
                         ion_conc, temperature,
                         **kwargs):
    """Create GROMACS simulation calls based on sim_type and input information.

    Parameters
    ----------
    sim_type : str
        Type of simualtion: only 'singlemol' and 'droplet' currently defined.
    INPUT_FILENAME : str or dict
        Input filename for singlemol simulations, dict of components for droplet simulations.
    INPUT_TYPE : str
        type of moleucle input for singlemol simulations.
    top_filename : str
        top filename.
    gmx_call : str or list
        Command call for gromacs CLI for mdrun.
    ion_conc : float
        Ion concentration.
    temperature : float
        Temperature in Kelvin.
    **kwargs : dict
        Optional args for fine tuning simulation calls.

    Returns
    -------
    gromacs_calls : dict
        Dictionary of GROMACS system calls.

    """
    gromacs_calls = {}
    if sim_type == "singlemol":
        gromacs_calls = singlemolrunner.create_full_commands_from_input_structure(INPUT_FILENAME,
                                                                          INPUT_TYPE,
                                                                          top_filename=top_filename,
                                                                          gmx_call=gmx_call,
                                                                          ion_conc=ion_conc,
                                                                          temperature=temperature,
                                                                          **kwargs)
    elif sim_type == "droplet":
        kwargs.update({"input_type":"dict" if INPUT_TYPE != "JSON" else "JSON"})
        gromacs_calls = dropletrunner.create_full_gromacs_commands_from_inputtype(INPUT_FILENAME, 
                                                                                   
                                                                          top_filename=top_filename,
                                                                          gmx_call=gmx_call,
                                                                          ion_conc=ion_conc,
                                                                          temperature=temperature,
                                                                                  **kwargs)
    elif sim_type == "slab":
        kwargs.update({"input_type":"dict" if INPUT_TYPE != "JSON" else "JSON"})
        gromacs_calls = slabrunner.create_full_gromacs_commands_from_inputtype(INPUT_FILENAME, 
                                                                          top_filename=top_filename,
                                                                          gmx_call=gmx_call,
                                                                          ion_conc=ion_conc,
                                                                          temperature=temperature,
                                                                                  **kwargs)

    STATUS_LOGGER.info("GROMACS calls:")
    STATUS_LOGGER.info(gromacs_calls)
    return gromacs_calls

def run_simulation_commands(sim_type, gromacs_calls,ref_time=None):
    """Run simulation commands.

    Parameters
    ----------
    sim_type : str
        Type of simualtion: only 'singlemol' and 'droplet' currently defined.
    gromacs_calls : dict
        Dictionary of GROMACS system calls.

    Returns
    -------
    int:
        0 on success, 1 on error, None if sim_type not recognised.

    """
    exit_state = 1
    if sim_type == "singlemol":
        exit_state = run_single_mol_simulation(gromacs_calls,ref_time)
    elif sim_type == "droplet":
        exit_state = run_droplet_simulation(gromacs_calls,ref_time)
    elif sim_type == "slab":
        exit_state = run_slab_simulation(gromacs_calls, ref_time)
        
    return exit_state

def run_slab_simulation(gromacs_calls,ref_time):
    """Run GROMACS slab protocol.

    Parameters
    ----------
    GROMACS_CALLS : dict
        Dictionary of GROMACS system calls.

    Returns
    -------
    int:
        0 on success, 1 on error.

    """
    
    try:
        STATUS_LOGGER.info("Setup complete, starting calculations")
        if not pathlib.Path(gromacs_calls["small_editconf"][gromacs_calls["small_editconf"].index("-o")+1]).is_file():
            editconf_call = systemcaller.call_program(gromacs_calls["small_editconf"])
            STATUS_LOGGER.info("Completed small_editconf step errors:\n%s", editconf_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_editconf step:\n%s", editconf_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_EM_grompp"][gromacs_calls["small_EM_grompp"].index("-o")+1]).is_file():
            small_EM_grompp_call = systemcaller.call_program(gromacs_calls["small_EM_grompp"])
            STATUS_LOGGER.info("Completed small_EM_grompp step errors:\n%s", small_EM_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EM_grompp step:\n%s", small_EM_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_EM_mdrun"][gromacs_calls["small_EM_mdrun"].index("-c")+1]).is_file():
            small_EM_mdrun_call = systemcaller.call_program(gromacs_calls["small_EM_mdrun"])
            STATUS_LOGGER.info("Completed small_EM_mdrun step errors:\n%s", small_EM_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EM_mdrun step:\n%s", small_EM_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_EQ_grompp"][gromacs_calls["small_EQ_grompp"].index("-o")+1]).is_file():
            small_EQ_grompp_call = systemcaller.call_program(gromacs_calls["small_EQ_grompp"])
            STATUS_LOGGER.info("Completed small_EQ_grompp step errors:\n%s", small_EQ_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EQ_grompp step:\n%s", small_EQ_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_EQ_mdrun"][gromacs_calls["small_EQ_mdrun"].index("-c")+1]).is_file():
            small_EQ_mdrun_call = systemcaller.call_program(gromacs_calls["small_EQ_mdrun"])
            STATUS_LOGGER.info("Completed small_EQ_mdrun step errors:\n%s", small_EQ_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EQ_mdrun step:\n%s", small_EQ_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_NPT_grompp"][gromacs_calls["small_NPT_grompp"].index("-o")+1]).is_file():
            small_EQ_NPT_grompp_call = systemcaller.call_program(gromacs_calls["small_NPT_grompp"])
            STATUS_LOGGER.info("Completed small_EQ_grompp step errors:\n%s", small_EQ_NPT_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EQ_grompp step:\n%s", small_EQ_NPT_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_NPT_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_NPT_mdrun"][gromacs_calls["small_NPT_mdrun"].index("-c")+1]).is_file():
            small_EQ_NPT_mdrun_call = systemcaller.call_program(gromacs_calls["small_NPT_mdrun"])
            STATUS_LOGGER.info("Completed small_EQ_mdrun step errors:\n%s", small_EQ_NPT_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EQ_mdrun step:\n%s", small_EQ_NPT_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_NPT_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["trjconv"][gromacs_calls["trjconv"].index("-o")+1]).is_file():
            trjconv_call = systemcaller.call_program(" ".join(gromacs_calls["trjconv"]), shell=True)
            STATUS_LOGGER.info("Completed trjconv step errors:\n%s", trjconv_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed trjconv step:\n%s", trjconv_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: trjconv")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_editconf"][gromacs_calls["large_editconf"].index("-o")+1]).is_file():
            large_editconf_call = systemcaller.call_program(gromacs_calls["large_editconf"])
            STATUS_LOGGER.info("Completed large_editconf step errors:\n%s", large_editconf_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_editconf step:\n%s", large_editconf_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_editconf")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_EM_grompp"][gromacs_calls["large_EM_grompp"].index("-o")+1]).is_file():
            large_EM_grompp_call = systemcaller.call_program(gromacs_calls["large_EM_grompp"])
            STATUS_LOGGER.info("Completed large_EM_grompp step errors:\n%s", large_EM_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_EM_grompp step:\n%s", large_EM_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_EM_mdrun"][gromacs_calls["large_EM_mdrun"].index("-c")+1]).is_file():
            large_EM_mdrun_call = systemcaller.call_program(gromacs_calls["large_EM_mdrun"])
            STATUS_LOGGER.info("Completed large_EM_mdrun step errors:\n%s", large_EM_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_EM_mdrun step:\n%s", large_EM_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_EQ_grompp"][gromacs_calls["large_EQ_grompp"].index("-o")+1]).is_file():
            large_EQ_grompp_call = systemcaller.call_program(gromacs_calls["large_EQ_grompp"])
            STATUS_LOGGER.info("Completed large_EQ_grompp step errors:\n%s", large_EQ_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_EQ_grompp step:\n%s", large_EQ_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_EQ_mdrun"][gromacs_calls["large_EQ_mdrun"].index("-c")+1]).is_file():
            large_EQ_mdrun_call = systemcaller.call_program(gromacs_calls["large_EQ_mdrun"])
            STATUS_LOGGER.info("Completed large_EQ_mdrun step errors:\n%s", large_EQ_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_EQ_mdrun step:\n%s", large_EQ_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_EQ_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
    except CalledProcessError as err:
        STATUS_LOGGER.error("Error when running command, Calculation stopped.")
        STATUS_LOGGER.info("Error: %s", err)
        return 1
    finally:
        STATUS_LOGGER.info("Process exit")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        return 0

def run_droplet_simulation(gromacs_calls, ref_time):
    """Run GROMACS droplet protocol.

    Parameters
    ----------
    GROMACS_CALLS : dict
        Dictionary of GROMACS system calls.

    Returns
    -------
    int:
        0 on success, 1 on error.

    """
    
    try:
        STATUS_LOGGER.info("Setup complete, starting calculations")
        if not pathlib.Path(gromacs_calls["small_editconf"][gromacs_calls["small_editconf"].index("-o")+1]).is_file():
            editconf_call = systemcaller.call_program(gromacs_calls["small_editconf"])
            STATUS_LOGGER.info("Completed small_editconf step errors:\n%s", editconf_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_editconf step:\n%s", editconf_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_EM_grompp"][gromacs_calls["small_EM_grompp"].index("-o")+1]).is_file():
            small_EM_grompp_call = systemcaller.call_program(gromacs_calls["small_EM_grompp"])
            STATUS_LOGGER.info("Completed small_EM_grompp step errors:\n%s", small_EM_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EM_grompp step:\n%s", small_EM_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_EM_mdrun"][gromacs_calls["small_EM_mdrun"].index("-c")+1]).is_file():
            small_EM_mdrun_call = systemcaller.call_program(gromacs_calls["small_EM_mdrun"])
            STATUS_LOGGER.info("Completed small_EM_mdrun step errors:\n%s", small_EM_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EM_mdrun step:\n%s", small_EM_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_EQ_grompp"][gromacs_calls["small_EQ_grompp"].index("-o")+1]).is_file():
            small_EQ_grompp_call = systemcaller.call_program(gromacs_calls["small_EQ_grompp"])
            STATUS_LOGGER.info("Completed small_EQ_grompp step errors:\n%s", small_EQ_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EQ_grompp step:\n%s", small_EQ_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["small_EQ_mdrun"][gromacs_calls["small_EQ_mdrun"].index("-c")+1]).is_file():
            small_EQ_mdrun_call = systemcaller.call_program(gromacs_calls["small_EQ_mdrun"])
            STATUS_LOGGER.info("Completed small_EQ_mdrun step errors:\n%s", small_EQ_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed small_EQ_mdrun step:\n%s", small_EQ_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["trjconv"][gromacs_calls["trjconv"].index("-o")+1]).is_file():
            trjconv_call = systemcaller.call_program(" ".join(gromacs_calls["trjconv"]), shell=True)
            STATUS_LOGGER.info("Completed trjconv step errors:\n%s", trjconv_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed trjconv step:\n%s", trjconv_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: trjconv")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_editconf"][gromacs_calls["large_editconf"].index("-o")+1]).is_file():
            large_editconf_call = systemcaller.call_program(gromacs_calls["large_editconf"])
            STATUS_LOGGER.info("Completed large_editconf step errors:\n%s", large_editconf_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_editconf step:\n%s", large_editconf_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_editconf")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_EM_grompp"][gromacs_calls["large_EM_grompp"].index("-o")+1]).is_file():
            large_EM_grompp_call = systemcaller.call_program(gromacs_calls["large_EM_grompp"])
            STATUS_LOGGER.info("Completed large_EM_grompp step errors:\n%s", large_EM_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_EM_grompp step:\n%s", large_EM_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_EM_mdrun"][gromacs_calls["large_EM_mdrun"].index("-c")+1]).is_file():
            large_EM_mdrun_call = systemcaller.call_program(gromacs_calls["large_EM_mdrun"])
            STATUS_LOGGER.info("Completed large_EM_mdrun step errors:\n%s", large_EM_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_EM_mdrun step:\n%s", large_EM_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_EQ_grompp"][gromacs_calls["large_EQ_grompp"].index("-o")+1]).is_file():
            large_EQ_grompp_call = systemcaller.call_program(gromacs_calls["large_EQ_grompp"])
            STATUS_LOGGER.info("Completed large_EQ_grompp step errors:\n%s", large_EQ_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_EQ_grompp step:\n%s", large_EQ_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(gromacs_calls["large_EQ_mdrun"][gromacs_calls["large_EQ_mdrun"].index("-c")+1]).is_file():
            large_EQ_mdrun_call = systemcaller.call_program(gromacs_calls["large_EQ_mdrun"])
            STATUS_LOGGER.info("Completed large_EQ_mdrun step errors:\n%s", large_EQ_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed large_EQ_mdrun step:\n%s", large_EQ_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: large_EQ_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
    except CalledProcessError as err:
        STATUS_LOGGER.error("Error when running command, Calculation stopped.")
        STATUS_LOGGER.info("Error: %s", err)
        return 1
    finally:
        STATUS_LOGGER.info("Process exit")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        return 0
    

def run_single_mol_simulation(GROMACS_CALLS,ref_time):
    """Run GROMACS single molecule protocol.

    Parameters
    ----------
    GROMACS_CALLS : dict
        Dictionary of GROMACS system calls.

    Returns
    -------
    int:
        0 on success, 1 on error.

    """
    
    try:
        STATUS_LOGGER.info("Setup complete, starting calculations")
        if not pathlib.Path(GROMACS_CALLS["editconf"][GROMACS_CALLS["editconf"].index("-o")+1]).is_file():
            editconf_call = systemcaller.call_program(GROMACS_CALLS["editconf"])
            STATUS_LOGGER.info("Completed editconf step errors:\n%s", editconf_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed editconf step:\n%s", editconf_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: editconf")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(GROMACS_CALLS["em_grompp"][GROMACS_CALLS["em_grompp"].index("-o")+1]).is_file():
            em_grompp_call = systemcaller.call_program(GROMACS_CALLS["em_grompp"])
            STATUS_LOGGER.info("Completed EM GROMPP step errors:\n%s", em_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed EM GROMPP step:\n%s", em_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: em_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(GROMACS_CALLS["em_mdrun"][GROMACS_CALLS["em_mdrun"].index("-c")+1]).is_file():
            em_mdrun_call = systemcaller.call_program(GROMACS_CALLS["em_mdrun"])
            STATUS_LOGGER.info("Completed EM MDRUN step errors:\n%s", em_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed EM MDRUN step:\n%s", em_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: em_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(GROMACS_CALLS["eq_grompp"][GROMACS_CALLS["eq_grompp"].index("-o")+1]).is_file():
            eq_grompp_call = systemcaller.call_program(GROMACS_CALLS["eq_grompp"])
            STATUS_LOGGER.info("Completed EQ GROMPP step errors:\n%s", eq_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed EQ GROMPP step:\n%s", eq_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: eq_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(GROMACS_CALLS["eq_mdrun"][GROMACS_CALLS["eq_mdrun"].index("-c")+1]).is_file():
            eq_mdrun_call = systemcaller.call_program(GROMACS_CALLS["eq_mdrun"])
            STATUS_LOGGER.info("Completed EQ MDRUN step errors:\n%s", eq_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed EQ MDRUN step:\n%s", eq_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: eq_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(GROMACS_CALLS["md_grompp"][GROMACS_CALLS["md_grompp"].index("-o")+1]).is_file():
            md_grompp_call = systemcaller.call_program(GROMACS_CALLS["md_grompp"])
            STATUS_LOGGER.info("Completed MD GROMPP step errors:\n%s", md_grompp_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed MD GROMPP step:\n%s", md_grompp_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: md_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(GROMACS_CALLS["md_mdrun"][GROMACS_CALLS["md_mdrun"].index("-c")+1]).is_file():
            md_mdrun_call = systemcaller.call_program(GROMACS_CALLS["md_mdrun"])
            STATUS_LOGGER.info("Completed MD MDRUN step errors:\n%s", md_mdrun_call.stderr.decode("UTF-8"))
            STATUS_LOGGER.info("Completed MD MDRUN step:\n%s", md_mdrun_call.stdout.decode("UTF-8"))
        else:
            STATUS_LOGGER.info("Step already complete: md_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
    except CalledProcessError as err:
        STATUS_LOGGER.error("Error when running command, Calculation stopped.")
        STATUS_LOGGER.info("Error: %s", err)
        return 1
    finally:
        STATUS_LOGGER.info("Process exit")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        return 0