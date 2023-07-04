# -*- coding: utf-8 -*-
"""
Script for running GROMACS calculations.

Acts as further abstraction layer to make python script writing more generic,
and allows processing to be more complex.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import time
import pathlib
import bpmsimulator.utils.systemcaller as systemcaller
from subprocess import CalledProcessError
import bpmsimulator.gromacs.dropletrunner as dropletnonptrunner
from bpmsimulator.gromacs import (
    dropletnptrunner,
    slabrunner,
    singlemolrunner,
    videorunner,
    lifetimerunner
)
from bpmsimulator.io import jsoninputreader, jsonwriter
import bpmsimulator.gromacs.mdpfilemaker as mdpfilemaker


logging.basicConfig()
# LOGGER for debugging operations
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)
# LOGGER for information from processing simulation
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)


def run_simulation(
    sim_type,
    INPUT_FILENAME,
    INPUT_TYPE,
    top_filename,
    gmx_call,
    ion_conc,
    temperature,
    **kwargs,
):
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
    kwargs.update({"temperature": temperature})
    mdpfiles = mdpfilemaker.process_mdp_data(sim_type, INPUT_TYPE, **kwargs)
    LOGGER.info(f"mdpfiles: {mdpfiles}")
    if mdpfiles is not None:
        kwargs.update({"mdpfiles": kwargs.get("mdpfiles", mdpfiles)})
    gromacs_calls = create_gromacs_calls(
        sim_type,
        INPUT_FILENAME,
        INPUT_TYPE,
        top_filename,
        gmx_call,
        ion_conc,
        kwargs.pop("temperature"),
        **kwargs,
    )
    calc_set_time = time.perf_counter()
    STATUS_LOGGER.info(f"File set up duration: {calc_set_time-ref_time}")
    return run_simulation_commands(sim_type, gromacs_calls, ref_time=ref_time)


def create_gromacs_calls(
    sim_type,
    INPUT_FILENAME,
    INPUT_TYPE,
    top_filename,
    gmx_call,
    ion_conc,
    temperature,
    **kwargs,
):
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
    command_json = kwargs.pop("command_json", "simulation_commands.json")
    if sim_type == "singlemol":
        gromacs_calls = singlemolrunner.create_full_commands_from_input_structure(
            INPUT_FILENAME,
            INPUT_TYPE,
            top_filename=top_filename,
            gmx_call=gmx_call,
            ion_concentration=ion_conc,
            temperature=temperature,
            **kwargs,
        )
        jsonwriter.write_json_file(gromacs_calls, command_json)
    elif sim_type == "droplet":
        kwargs.update({"input_type": "dict" if INPUT_TYPE != "JSON" else "JSON"})
        gromacs_calls = dropletnptrunner.create_full_gromacs_commands_from_inputtype(
            INPUT_FILENAME,
            top_filename=top_filename,
            gmx_call=gmx_call,
            ion_concentration=ion_conc,
            temperature=temperature,
            **kwargs,
        )
        jsonwriter.write_json_file(gromacs_calls, command_json)
    elif sim_type == "droplet_no_npt":
        kwargs.update({"input_type": "dict" if INPUT_TYPE != "JSON" else "JSON"})
        gromacs_calls = dropletnonptrunner.create_full_gromacs_commands_from_inputtype(
            INPUT_FILENAME,
            top_filename=top_filename,
            gmx_call=gmx_call,
            ion_concentration=ion_conc,
            temperature=temperature,
            **kwargs,
        )
        jsonwriter.write_json_file(gromacs_calls, command_json)
    elif sim_type == "slab":
        kwargs.update({"input_type": "dict" if INPUT_TYPE != "JSON" else "JSON"})
        gromacs_calls = slabrunner.create_full_gromacs_commands_from_inputtype(
            INPUT_FILENAME,
            top_filename=top_filename,
            gmx_call=gmx_call,
            ion_concentration=ion_conc,
            temperature=temperature,
            **kwargs,
        )
        jsonwriter.write_json_file(gromacs_calls, command_json)
    elif sim_type == "video":
        system_type = kwargs.pop("original_sim_type", "droplet")
        gromacs_calls = create_video_calls(
            command_json,
            system_type,
            INPUT_FILENAME,
            INPUT_TYPE,
            top_filename,
            gmx_call,
            ion_conc,
            temperature,
            **kwargs,
        )
    elif sim_type == "lifetime":
        system_type = kwargs.pop("original_sim_type", "droplet")
        gromacs_calls = create_lifetime_calls(
            command_json,
            system_type,
            INPUT_FILENAME,
            INPUT_TYPE,
            top_filename,
            gmx_call,
            ion_conc,
            temperature,
            **kwargs,
        )

    STATUS_LOGGER.info("GROMACS calls:")
    STATUS_LOGGER.info(gromacs_calls)
    return gromacs_calls


def create_video_calls(
    command_json,
    sim_type,
    INPUT_FILENAME,
    INPUT_TYPE,
    top_filename,
    gmx_call,
    ion_conc,
    temperature,
    **kwargs,
):
    """"""
    if pathlib.Path(command_json).is_file():
        original_commands = jsoninputreader.read_json_file(command_json)
        return videorunner.create_full_gromacs_commands(
            original_commands, sim_type, **kwargs
        )
    else:
        kwargs.update({"command_json": command_json})
        video_mdpfiles = kwargs.pop("mdpfiles")
        original_mdpfiles = mdpfilemaker.process_mdp_data(
            sim_type, INPUT_TYPE, **kwargs
        )
        LOGGER.info(f"mdpfiles: {original_mdpfiles}")
        if original_mdpfiles is not None:
            kwargs.update({"mdpfiles": kwargs.get("mdpfiles", original_mdpfiles)})
        original_commands = create_gromacs_calls(
            sim_type,
            INPUT_FILENAME,
            INPUT_TYPE,
            top_filename,
            gmx_call,
            ion_conc,
            temperature,
            **kwargs,
        )
        if video_mdpfiles is not None:
            kwargs.update({"mdpfiles": kwargs.get("mdpfiles", video_mdpfiles)})
        return videorunner.create_full_gromacs_commands(
            original_commands, sim_type, **kwargs
        )

def create_lifetime_calls(
    command_json,
    sim_type,
    INPUT_FILENAME,
    INPUT_TYPE,
    top_filename,
    gmx_call,
    ion_conc,
    temperature,
    **kwargs,
):
    """"""
    if pathlib.Path(command_json).is_file():
        original_commands = jsoninputreader.read_json_file(command_json)
        return lifetimerunner.create_full_gromacs_commands(
            original_commands, sim_type, **kwargs
        )
    else:
        kwargs.update({"command_json": command_json})
        lifetime_mdpfiles = kwargs.pop("mdpfiles")
        original_mdpfiles = mdpfilemaker.process_mdp_data(
            sim_type, INPUT_TYPE, **kwargs
        )
        LOGGER.info(f"mdpfiles: {original_mdpfiles}")
        if original_mdpfiles is not None:
            kwargs.update({"mdpfiles": kwargs.get("mdpfiles", original_mdpfiles)})
        original_commands = create_gromacs_calls(
            sim_type,
            INPUT_FILENAME,
            INPUT_TYPE,
            top_filename,
            gmx_call,
            ion_conc,
            temperature,
            **kwargs,
        )
        if lifetime_mdpfiles is not None:
            kwargs.update({"mdpfiles": kwargs.get("mdpfiles", lifetime_mdpfiles)})
        return lifetimerunner.create_full_gromacs_commands(
            original_commands, sim_type, **kwargs
        )


def run_simulation_commands(sim_type, gromacs_calls, ref_time=None):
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
        exit_state = run_single_mol_simulation(gromacs_calls, ref_time)
    elif sim_type == "droplet":
        exit_state = run_droplet_with_npt_simulation(gromacs_calls, ref_time)
    elif sim_type == "droplet_no_npt":
        exit_state = run_droplet_no_npt_simulation(gromacs_calls, ref_time)
    elif sim_type == "slab":
        exit_state = run_slab_simulation(gromacs_calls, ref_time)
    elif sim_type == "video":
        exit_state = run_video_simulation(gromacs_calls, ref_time)
    elif sim_type == "lifetime":
        exit_state = run_lifetime_simulation(gromacs_calls, ref_time)

    return exit_state


def run_slab_simulation(gromacs_calls, ref_time):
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
        if not pathlib.Path(
            gromacs_calls["small_editconf"][
                gromacs_calls["small_editconf"].index("-o") + 1
            ]
        ).is_file():
            editconf_call = systemcaller.call_program(gromacs_calls["small_editconf"])
            STATUS_LOGGER.info(
                "Completed small_editconf step errors:\n%s",
                editconf_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_editconf step:\n%s",
                editconf_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EM_grompp"][
                gromacs_calls["small_EM_grompp"].index("-o") + 1
            ]
        ).is_file():
            small_EM_grompp_call = systemcaller.call_program(
                gromacs_calls["small_EM_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed small_EM_grompp step errors:\n%s",
                small_EM_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EM_grompp step:\n%s",
                small_EM_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EM_mdrun"][
                gromacs_calls["small_EM_mdrun"].index("-c") + 1
            ]
        ).is_file():
            small_EM_mdrun_call = systemcaller.call_program(
                gromacs_calls["small_EM_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed small_EM_mdrun step errors:\n%s",
                small_EM_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EM_mdrun step:\n%s",
                small_EM_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EQ_grompp"][
                gromacs_calls["small_EQ_grompp"].index("-o") + 1
            ]
        ).is_file():
            small_EQ_grompp_call = systemcaller.call_program(
                gromacs_calls["small_EQ_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_grompp step errors:\n%s",
                small_EQ_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_grompp step:\n%s",
                small_EQ_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EQ_mdrun"][
                gromacs_calls["small_EQ_mdrun"].index("-c") + 1
            ]
        ).is_file():
            small_EQ_mdrun_call = systemcaller.call_program(
                gromacs_calls["small_EQ_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_mdrun step errors:\n%s",
                small_EQ_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_mdrun step:\n%s",
                small_EQ_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_NPT_grompp"][
                gromacs_calls["small_NPT_grompp"].index("-o") + 1
            ]
        ).is_file():
            small_EQ_NPT_grompp_call = systemcaller.call_program(
                gromacs_calls["small_NPT_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_grompp step errors:\n%s",
                small_EQ_NPT_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_grompp step:\n%s",
                small_EQ_NPT_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_NPT_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_NPT_mdrun"][
                gromacs_calls["small_NPT_mdrun"].index("-c") + 1
            ]
        ).is_file():
            small_EQ_NPT_mdrun_call = systemcaller.call_program(
                gromacs_calls["small_NPT_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_mdrun step errors:\n%s",
                small_EQ_NPT_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_mdrun step:\n%s",
                small_EQ_NPT_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_NPT_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["trjconv"][gromacs_calls["trjconv"].index("-o") + 1]
        ).is_file():
            trjconv_call = systemcaller.call_program(
                " ".join(gromacs_calls["trjconv"]), shell=True
            )
            STATUS_LOGGER.info(
                "Completed trjconv step errors:\n%s",
                trjconv_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed trjconv step:\n%s", trjconv_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: trjconv")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["trjconv_cluster"][gromacs_calls["trjconv_cluster"].index("-o") + 1]
        ).is_file():
            trjconv_call = systemcaller.call_program(
                " ".join(gromacs_calls["trjconv_cluster"]), shell=True
            )
            STATUS_LOGGER.info(
                "Completed trjconv cluster step errors:\n%s",
                trjconv_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed trjconv cluster step:\n%s", trjconv_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: trjconv_cluster")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_editconf"][
                gromacs_calls["large_editconf"].index("-o") + 1
            ]
        ).is_file():
            large_editconf_call = systemcaller.call_program(
                gromacs_calls["large_editconf"]
            )
            STATUS_LOGGER.info(
                "Completed large_editconf step errors:\n%s",
                large_editconf_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_editconf step:\n%s",
                large_editconf_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_editconf")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EM_grompp"][
                gromacs_calls["large_EM_grompp"].index("-o") + 1
            ]
        ).is_file():
            large_EM_grompp_call = systemcaller.call_program(
                gromacs_calls["large_EM_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed large_EM_grompp step errors:\n%s",
                large_EM_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EM_grompp step:\n%s",
                large_EM_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EM_mdrun"][
                gromacs_calls["large_EM_mdrun"].index("-c") + 1
            ]
        ).is_file():
            large_EM_mdrun_call = systemcaller.call_program(
                gromacs_calls["large_EM_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed large_EM_mdrun step errors:\n%s",
                large_EM_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EM_mdrun step:\n%s",
                large_EM_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EQ_grompp"][
                gromacs_calls["large_EQ_grompp"].index("-o") + 1
            ]
        ).is_file():
            large_EQ_grompp_call = systemcaller.call_program(
                gromacs_calls["large_EQ_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_grompp step errors:\n%s",
                large_EQ_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_grompp step:\n%s",
                large_EQ_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EQ_mdrun"][
                gromacs_calls["large_EQ_mdrun"].index("-c") + 1
            ]
        ).is_file():
            large_EQ_mdrun_call = systemcaller.call_program(
                gromacs_calls["large_EQ_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_mdrun step errors:\n%s",
                large_EQ_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_mdrun step:\n%s",
                large_EQ_mdrun_call.stdout.decode("UTF-8"),
            )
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


def run_droplet_no_npt_simulation(gromacs_calls, ref_time):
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
        if not pathlib.Path(
            gromacs_calls["small_editconf"][
                gromacs_calls["small_editconf"].index("-o") + 1
            ]
        ).is_file():
            editconf_call = systemcaller.call_program(gromacs_calls["small_editconf"])
            STATUS_LOGGER.info(
                "Completed small_editconf step errors:\n%s",
                editconf_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_editconf step:\n%s",
                editconf_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EM_grompp"][
                gromacs_calls["small_EM_grompp"].index("-o") + 1
            ]
        ).is_file():
            small_EM_grompp_call = systemcaller.call_program(
                gromacs_calls["small_EM_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed small_EM_grompp step errors:\n%s",
                small_EM_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EM_grompp step:\n%s",
                small_EM_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EM_mdrun"][
                gromacs_calls["small_EM_mdrun"].index("-c") + 1
            ]
        ).is_file():
            small_EM_mdrun_call = systemcaller.call_program(
                gromacs_calls["small_EM_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed small_EM_mdrun step errors:\n%s",
                small_EM_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EM_mdrun step:\n%s",
                small_EM_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EQ_grompp"][
                gromacs_calls["small_EQ_grompp"].index("-o") + 1
            ]
        ).is_file():
            small_EQ_grompp_call = systemcaller.call_program(
                gromacs_calls["small_EQ_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_grompp step errors:\n%s",
                small_EQ_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_grompp step:\n%s",
                small_EQ_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EQ_mdrun"][
                gromacs_calls["small_EQ_mdrun"].index("-c") + 1
            ]
        ).is_file():
            small_EQ_mdrun_call = systemcaller.call_program(
                gromacs_calls["small_EQ_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_mdrun step errors:\n%s",
                small_EQ_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_mdrun step:\n%s",
                small_EQ_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["trjconv"][gromacs_calls["trjconv"].index("-o") + 1]
        ).is_file():
            trjconv_call = systemcaller.call_program(
                " ".join(gromacs_calls["trjconv"]), shell=True
            )
            STATUS_LOGGER.info(
                "Completed trjconv step errors:\n%s",
                trjconv_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed trjconv step:\n%s", trjconv_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: trjconv")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["trjconv_cluster"][gromacs_calls["trjconv_cluster"].index("-o") + 1]
        ).is_file():
            trjconv_call = systemcaller.call_program(
                " ".join(gromacs_calls["trjconv_cluster"]), shell=True
            )
            STATUS_LOGGER.info(
                "Completed trjconv cluster step errors:\n%s",
                trjconv_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed trjconv cluster step:\n%s", trjconv_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: trjconv_cluster")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_editconf"][
                gromacs_calls["large_editconf"].index("-o") + 1
            ]
        ).is_file():
            large_editconf_call = systemcaller.call_program(
                gromacs_calls["large_editconf"]
            )
            STATUS_LOGGER.info(
                "Completed large_editconf step errors:\n%s",
                large_editconf_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_editconf step:\n%s",
                large_editconf_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_editconf")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EM_grompp"][
                gromacs_calls["large_EM_grompp"].index("-o") + 1
            ]
        ).is_file():
            large_EM_grompp_call = systemcaller.call_program(
                gromacs_calls["large_EM_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed large_EM_grompp step errors:\n%s",
                large_EM_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EM_grompp step:\n%s",
                large_EM_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EM_mdrun"][
                gromacs_calls["large_EM_mdrun"].index("-c") + 1
            ]
        ).is_file():
            large_EM_mdrun_call = systemcaller.call_program(
                gromacs_calls["large_EM_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed large_EM_mdrun step errors:\n%s",
                large_EM_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EM_mdrun step:\n%s",
                large_EM_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EQ_grompp"][
                gromacs_calls["large_EQ_grompp"].index("-o") + 1
            ]
        ).is_file():
            large_EQ_grompp_call = systemcaller.call_program(
                gromacs_calls["large_EQ_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_grompp step errors:\n%s",
                large_EQ_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_grompp step:\n%s",
                large_EQ_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EQ_mdrun"][
                gromacs_calls["large_EQ_mdrun"].index("-c") + 1
            ]
        ).is_file():
            large_EQ_mdrun_call = systemcaller.call_program(
                gromacs_calls["large_EQ_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_mdrun step errors:\n%s",
                large_EQ_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_mdrun step:\n%s",
                large_EQ_mdrun_call.stdout.decode("UTF-8"),
            )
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


def run_droplet_with_npt_simulation(gromacs_calls, ref_time):
    """Run GROMACS droplet protocol with NPT step.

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
        if not pathlib.Path(
            gromacs_calls["small_editconf"][
                gromacs_calls["small_editconf"].index("-o") + 1
            ]
        ).is_file():
            editconf_call = systemcaller.call_program(gromacs_calls["small_editconf"])
            STATUS_LOGGER.info(
                "Completed small_editconf step errors:\n%s",
                editconf_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_editconf step:\n%s",
                editconf_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EM_grompp"][
                gromacs_calls["small_EM_grompp"].index("-o") + 1
            ]
        ).is_file():
            small_EM_grompp_call = systemcaller.call_program(
                gromacs_calls["small_EM_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed small_EM_grompp step errors:\n%s",
                small_EM_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EM_grompp step:\n%s",
                small_EM_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EM_mdrun"][
                gromacs_calls["small_EM_mdrun"].index("-c") + 1
            ]
        ).is_file():
            small_EM_mdrun_call = systemcaller.call_program(
                gromacs_calls["small_EM_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed small_EM_mdrun step errors:\n%s",
                small_EM_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EM_mdrun step:\n%s",
                small_EM_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EQ_grompp"][
                gromacs_calls["small_EQ_grompp"].index("-o") + 1
            ]
        ).is_file():
            small_EQ_grompp_call = systemcaller.call_program(
                gromacs_calls["small_EQ_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_grompp step errors:\n%s",
                small_EQ_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_grompp step:\n%s",
                small_EQ_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EQ_mdrun"][
                gromacs_calls["small_EQ_mdrun"].index("-c") + 1
            ]
        ).is_file():
            small_EQ_mdrun_call = systemcaller.call_program(
                gromacs_calls["small_EQ_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_mdrun step errors:\n%s",
                small_EQ_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_mdrun step:\n%s",
                small_EQ_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EQ_NPT_grompp"][
                gromacs_calls["small_EQ_NPT_grompp"].index("-o") + 1
            ]
        ).is_file():
            small_EQ_NPT_grompp_call = systemcaller.call_program(
                gromacs_calls["small_EQ_NPT_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_NPT_grompp step errors:\n%s",
                small_EQ_NPT_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_NPT_grompp step:\n%s",
                small_EQ_NPT_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_NPT_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["small_EQ_NPT_mdrun"][
                gromacs_calls["small_EQ_NPT_mdrun"].index("-c") + 1
            ]
        ).is_file():
            small_EQ_NPT_mdrun_call = systemcaller.call_program(
                gromacs_calls["small_EQ_NPT_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_NPT_mdrun step errors:\n%s",
                small_EQ_NPT_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed small_EQ_NPT_mdrun step:\n%s",
                small_EQ_NPT_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: small_EQ_NPT_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["trjconv"][gromacs_calls["trjconv"].index("-o") + 1]
        ).is_file():
            trjconv_call = systemcaller.call_program(
                " ".join(gromacs_calls["trjconv"]), shell=True
            )
            STATUS_LOGGER.info(
                "Completed trjconv step errors:\n%s",
                trjconv_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed trjconv step:\n%s", trjconv_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: trjconv")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["trjconv_cluster"][gromacs_calls["trjconv_cluster"].index("-o") + 1]
        ).is_file():
            trjconv_call = systemcaller.call_program(
                " ".join(gromacs_calls["trjconv_cluster"]), shell=True
            )
            STATUS_LOGGER.info(
                "Completed trjconv cluster step errors:\n%s",
                trjconv_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed trjconv cluster step:\n%s", trjconv_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: trjconv_cluster")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_editconf"][
                gromacs_calls["large_editconf"].index("-o") + 1
            ]
        ).is_file():
            large_editconf_call = systemcaller.call_program(
                gromacs_calls["large_editconf"]
            )
            STATUS_LOGGER.info(
                "Completed large_editconf step errors:\n%s",
                large_editconf_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_editconf step:\n%s",
                large_editconf_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_editconf")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EM_grompp"][
                gromacs_calls["large_EM_grompp"].index("-o") + 1
            ]
        ).is_file():
            large_EM_grompp_call = systemcaller.call_program(
                gromacs_calls["large_EM_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed large_EM_grompp step errors:\n%s",
                large_EM_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EM_grompp step:\n%s",
                large_EM_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EM_mdrun"][
                gromacs_calls["large_EM_mdrun"].index("-c") + 1
            ]
        ).is_file():
            large_EM_mdrun_call = systemcaller.call_program(
                gromacs_calls["large_EM_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed large_EM_mdrun step errors:\n%s",
                large_EM_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EM_mdrun step:\n%s",
                large_EM_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EM_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EQ_grompp"][
                gromacs_calls["large_EQ_grompp"].index("-o") + 1
            ]
        ).is_file():
            large_EQ_grompp_call = systemcaller.call_program(
                gromacs_calls["large_EQ_grompp"]
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_grompp step errors:\n%s",
                large_EQ_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_grompp step:\n%s",
                large_EQ_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: large_EQ_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            gromacs_calls["large_EQ_mdrun"][
                gromacs_calls["large_EQ_mdrun"].index("-c") + 1
            ]
        ).is_file():
            large_EQ_mdrun_call = systemcaller.call_program(
                gromacs_calls["large_EQ_mdrun"]
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_mdrun step errors:\n%s",
                large_EQ_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed large_EQ_mdrun step:\n%s",
                large_EQ_mdrun_call.stdout.decode("UTF-8"),
            )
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


def run_single_mol_simulation(GROMACS_CALLS, ref_time):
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
        if not pathlib.Path(
            GROMACS_CALLS["editconf"][GROMACS_CALLS["editconf"].index("-o") + 1]
        ).is_file():
            editconf_call = systemcaller.call_program(GROMACS_CALLS["editconf"])
            STATUS_LOGGER.info(
                "Completed editconf step errors:\n%s",
                editconf_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed editconf step:\n%s", editconf_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: editconf")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            GROMACS_CALLS["em_grompp"][GROMACS_CALLS["em_grompp"].index("-o") + 1]
        ).is_file():
            em_grompp_call = systemcaller.call_program(GROMACS_CALLS["em_grompp"])
            STATUS_LOGGER.info(
                "Completed EM GROMPP step errors:\n%s",
                em_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed EM GROMPP step:\n%s", em_grompp_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: em_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            GROMACS_CALLS["em_mdrun"][GROMACS_CALLS["em_mdrun"].index("-c") + 1]
        ).is_file():
            em_mdrun_call = systemcaller.call_program(GROMACS_CALLS["em_mdrun"])
            STATUS_LOGGER.info(
                "Completed EM MDRUN step errors:\n%s",
                em_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed EM MDRUN step:\n%s", em_mdrun_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: em_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            GROMACS_CALLS["eq_grompp"][GROMACS_CALLS["eq_grompp"].index("-o") + 1]
        ).is_file():
            eq_grompp_call = systemcaller.call_program(GROMACS_CALLS["eq_grompp"])
            STATUS_LOGGER.info(
                "Completed EQ GROMPP step errors:\n%s",
                eq_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed EQ GROMPP step:\n%s", eq_grompp_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: eq_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            GROMACS_CALLS["eq_mdrun"][GROMACS_CALLS["eq_mdrun"].index("-c") + 1]
        ).is_file():
            eq_mdrun_call = systemcaller.call_program(GROMACS_CALLS["eq_mdrun"])
            STATUS_LOGGER.info(
                "Completed EQ MDRUN step errors:\n%s",
                eq_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed EQ MDRUN step:\n%s", eq_mdrun_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: eq_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            GROMACS_CALLS["md_grompp"][GROMACS_CALLS["md_grompp"].index("-o") + 1]
        ).is_file():
            md_grompp_call = systemcaller.call_program(GROMACS_CALLS["md_grompp"])
            STATUS_LOGGER.info(
                "Completed MD GROMPP step errors:\n%s",
                md_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed MD GROMPP step:\n%s", md_grompp_call.stdout.decode("UTF-8")
            )
        else:
            STATUS_LOGGER.info("Step already complete: md_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            GROMACS_CALLS["md_mdrun"][GROMACS_CALLS["md_mdrun"].index("-c") + 1]
        ).is_file():
            md_mdrun_call = systemcaller.call_program(GROMACS_CALLS["md_mdrun"])
            STATUS_LOGGER.info(
                "Completed MD MDRUN step errors:\n%s",
                md_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed MD MDRUN step:\n%s", md_mdrun_call.stdout.decode("UTF-8")
            )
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


def run_video_simulation(GROMACS_CALLS, ref_time):
    """"""

    try:
        STATUS_LOGGER.info("Setup complete, starting calculations")
        if not pathlib.Path(
            GROMACS_CALLS["video_trjconv"][
                GROMACS_CALLS["video_trjconv"].index("-o") + 1
            ]
        ).is_file():
            video_trjconv_call = systemcaller.call_program(
                " ".join(GROMACS_CALLS["video_trjconv"]), shell=True
            )
            STATUS_LOGGER.info(
                "Completed VIDEO TRJCONV step errors:\n%s",
                video_trjconv_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed VIDEO TRJCONV step:\n%s",
                video_trjconv_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: video_trjconv")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            GROMACS_CALLS["video_grompp"][GROMACS_CALLS["video_grompp"].index("-o") + 1]
        ).is_file():
            video_grompp_call = systemcaller.call_program(GROMACS_CALLS["video_grompp"])
            STATUS_LOGGER.info(
                "Completed VIDEO GROMPP step errors:\n%s",
                video_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed VIDEO GROMPP step:\n%s",
                video_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: video_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")

        if not pathlib.Path(
            GROMACS_CALLS["video_mdrun"][GROMACS_CALLS["video_mdrun"].index("-c") + 1]
        ).is_file():
            video_mdrun_call = systemcaller.call_program(GROMACS_CALLS["video_mdrun"])
            STATUS_LOGGER.info(
                "Completed VIDEO MDRUN step errors:\n%s",
                video_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed VIDEO MDRUN step:\n%s",
                video_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: em_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
    except CalledProcessError as err:
        STATUS_LOGGER.error("Error when running command, Calculation stopped.")
        STATUS_LOGGER.info("Error: %s", err)
        return 1
    finally:
        STATUS_LOGGER.info("Process exit")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        return 0

def run_lifetime_simulation(GROMACS_CALLS, ref_time):
    """"""
    LOGGER.info(f"gromacs calls: {GROMACS_CALLS}")
    try:
        STATUS_LOGGER.info("Setup complete, starting calculations")
        if not pathlib.Path(
            GROMACS_CALLS["lifetime_trjconv"][
                GROMACS_CALLS["lifetime_trjconv"].index("-o") + 1
            ]
        ).is_file():
            lifetime_trjconv_call = systemcaller.call_program(
                " ".join(GROMACS_CALLS["lifetime_trjconv"]), shell=True
            )
            STATUS_LOGGER.info(
                "Completed lifetime TRJCONV step errors:\n%s",
                lifetime_trjconv_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed lifetime TRJCONV step:\n%s",
                lifetime_trjconv_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: lifetime_trjconv")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        if not pathlib.Path(
            GROMACS_CALLS["lifetime_grompp"][GROMACS_CALLS["lifetime_grompp"].index("-o") + 1]
        ).is_file():
            lifetime_grompp_call = systemcaller.call_program(GROMACS_CALLS["lifetime_grompp"])
            STATUS_LOGGER.info(
                "Completed lifetime GROMPP step errors:\n%s",
                lifetime_grompp_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed lifetime GROMPP step:\n%s",
                lifetime_grompp_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: lifetime_grompp")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")

        if not pathlib.Path(
            GROMACS_CALLS["lifetime_mdrun"][GROMACS_CALLS["lifetime_mdrun"].index("-c") + 1]
        ).is_file():
            lifetime_mdrun_call = systemcaller.call_program(GROMACS_CALLS["lifetime_mdrun"])
            STATUS_LOGGER.info(
                "Completed lifetime MDRUN step errors:\n%s",
                lifetime_mdrun_call.stderr.decode("UTF-8"),
            )
            STATUS_LOGGER.info(
                "Completed lifetime MDRUN step:\n%s",
                lifetime_mdrun_call.stdout.decode("UTF-8"),
            )
        else:
            STATUS_LOGGER.info("Step already complete: em_mdrun")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
    except CalledProcessError as err:
        STATUS_LOGGER.error("Error when running command, Calculation stopped.")
        STATUS_LOGGER.info("Error: %s", err)
        return 1
    finally:
        STATUS_LOGGER.info("Process exit")
        STATUS_LOGGER.info(f"Time from reference: {time.perf_counter()-ref_time}")
        return 0