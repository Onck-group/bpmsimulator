# -*- coding: utf-8 -*-
"""
Organise input for GROMACS calls with subprocess.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)


def generate_edit_conf_args(**kwargs):
    """Generate arguments for editconf call.

    Parameters
    ----------
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    arg_list : list
        list of arguments to call gmx editconf with subprocess.

    """
    arg_list = ["gmx", "editconf"]
    arg_list += ["-f", kwargs.get("input_pdb")]
    arg_list += ["-o", kwargs.get("output_pdb")]
    arg_list += ["-c", "-pbc"]
    arg_list += ["-bt", kwargs.get("boxtype", "cubic")]
    box_size = kwargs.get("boxsize")
    if isinstance(box_size, (float, int, str)):
        arg_list += ["-box", str(box_size), str(box_size), str(box_size)]
    elif isinstance(box_size, np.ndarray):
        arg_list += ["-box", str(box_size[0]), str(box_size[1]), str(box_size[2])]
    if "center" in kwargs.keys():
        center = kwargs.get("center")
        if isinstance(center, (float, int, str)):
            arg_list += ["-center", str(center), str(center), str(center)]
        elif isinstance(center, np.ndarray):
            arg_list += ["-center", str(center[0]), str(center[1]), str(center[2])]

    # arg_list += ["-conect"]
    return arg_list


def generate_trjconv_args(**kwargs):
    """"""
    arg_list = ["gmx", "trjconv"]
    arg_list += ["-f", kwargs.get("input_pdb")]
    arg_list += ["-s", kwargs.get("tpr")]
    arg_list += ["-o", kwargs.get("output_pdb")]
    arg_list += [
        "-pbc",
        kwargs.get("pbc", "whole"),
    ]
    if kwargs.get("centersystem", False):
        arg_list += ["-center", "<<EOF\n 0\n 0\n 0 EOF"]
        return arg_list
    arg_list += ["<<EOF\n 0\nEOF"]
    return arg_list


def generate_grompp_args(**kwargs):
    """"""
    arg_list = ["gmx", "grompp"]
    arg_list += ["-f", kwargs.get("mdp")]
    arg_list += ["-c", kwargs.get("pdb")]
    arg_list += ["-p", kwargs.get("top")]
    arg_list += ["-n", kwargs.get("ndx")]
    arg_list += ["-o", kwargs.get("tpr_out")]
    arg_list += ["-maxwarn", str(kwargs.get("maxwarn", 10))]
    arg_list += ["-po", kwargs.get("mdout")]
    return arg_list


def generate_mdrun_args(gmx_call, threadset=False, **kwargs):
    """"""
    LOGGER.debug(f"gmx_call: {gmx_call} threadset: {threadset}, kwargs: {kwargs}")
    if isinstance(gmx_call, str):
        arg_list = [gmx_call, "mdrun"]
    else:
        LOGGER.debug(f"gmx_call: {gmx_call} threadset: {threadset}")
        LOGGER.debug(f"gmx call : {gmx_call[0] == 'mpirun'}")
        if (threadset and gmx_call[0] == "mpirun"):
            LOGGER.debug(f"")
            threadsetter = "-np"
            arg_list = [
                gmx_call[0],
                threadsetter,
                str(kwargs.get("nthreads", 1)),
                gmx_call[1],
                "mdrun",
                # "-nt",
                # str(kwargs.get("nthreads", 1))
            ]
        elif (threadset and gmx_call[0] == "srun"):
            threadsetter = "--ntasks"
            arg_list = [
                gmx_call[0],
                threadsetter,
                str(kwargs.get("nthreads", 1)),
                gmx_call[1],
                "mdrun",
                # "-nt",
                # str(kwargs.get("nthreads", 1))
            ]
        else:
            LOGGER.debug("No threadsetting.")
            arg_list = gmx_call + ["mdrun"]
    arg_list += ["-s", kwargs.get("tpr")]
    arg_list += ["-o", kwargs.get("trr")]
    arg_list += ["-c", kwargs.get("pdb")]
    arg_list += ["-g", kwargs.get("log")]
    arg_list += ["-e", kwargs.get("edr")]
    arg_list += ["-cpo", kwargs.get("cpt_file")]
    arg_list += ["-cpi", kwargs.get("cpt_file")]
    arg_list += ["-table", kwargs.get("nonbonded_potential_file")]
    bonded_files = kwargs.get("bonded_potential_files", [])
    if len(bonded_files) > 0:
        arg_list += ["-tableb", *bonded_files]
    if kwargs.get("pairstable", None):
        arg_list += ["-tablep", kwargs.get("pairstable")]
    if kwargs.get("maxh", None):
        arg_list += ["-maxh", str(kwargs.get("maxh"))]
    return arg_list
