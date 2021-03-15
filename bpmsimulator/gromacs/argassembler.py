# -*- coding: utf-8 -*-
"""
Organise input for GROMACS calls with subprocess.

:Authors:
    Mark Driver <mdd31>
"""

import logging


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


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
    box_size=str(kwargs.get("boxsize"))
    arg_list += ["-box", box_size, box_size, box_size]
    if "center" in kwargs.keys():
        center = str(kwargs.get("center"))
        arg_list += ["-center", center, center, center]
    
    # arg_list += ["-conect"]
    return arg_list

def generate_trjconv_args(**kwargs):
    ""
    arg_list = ["gmx", "trjconv"]
    arg_list += ["-f", kwargs.get("input_pdb")]
    arg_list += ["-s", kwargs.get("tpr")]
    arg_list += ["-o", kwargs.get("output_pdb")]
    arg_list += ["-pbc", "whole"]
    return arg_list

def generate_grompp_args(**kwargs):
    ""
    arg_list = ["gmx", "grompp"]
    arg_list += ["-f", kwargs.get("mdp")]
    arg_list += ["-c", kwargs.get("pdb")]
    arg_list += ["-p", kwargs.get("top")]
    arg_list += ["-n", kwargs.get("ndx")]
    arg_list += ["-o", kwargs.get("tpr_out")]
    arg_list += ["-maxwarn", str(kwargs.get("maxwarn", 4))]
    return arg_list
    
    
def generate_mdrun_args(gmx_call, threadset=False, **kwargs):
    ""
    if isinstance(gmx_call, str):
        arg_list = [gmx_call, "mdrun"]
    else:
        arg_list = gmx_call + ["mdrun"]
    arg_list += ["-s", kwargs.get("tpr")]
    arg_list += ["-o", kwargs.get("trr")]
    arg_list += ["-c", kwargs.get("pdb")]
    arg_list += ["-g", kwargs.get("log")]
    arg_list += ["-e", kwargs.get("edr")]
    if threadset:
        arg_list += ["-nt", str(kwargs.get("nthreads", 1))]
    arg_list += ["-v"]
    arg_list += ["-table", kwargs.get("nonbonded_potential_file")]
    arg_list += ["-tableb", *kwargs.get("bonded_potential_files", [])]
    if kwargs.get("maxh", None):
        arg_list += ["-maxh", str(kwargs.get("maxh"))]
    return arg_list