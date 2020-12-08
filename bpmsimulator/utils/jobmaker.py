# -*- coding: utf-8 -*-
"""
Make job and python files for calculations.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import os
import pathlib
import shutil
import bpmsimulator.gromacs.pythonjob_writer as grompy
import bpmsimulator.openmm.pythonjobwriter as openmmpy
import bpmsimulator.hpc.slurmjobwriter as slurmwriter

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_job_folder(input_filename, input_suffix=".txt", **kwargs):
    ""
    input_file_path = pathlib.Path(input_filename)
    directory_name = input_file_path.name.split(".")[0]
    create_directory(directory_name)
    input_file = copy_input_file(input_filename, directory_name)
    python_filename = create_filename(input_file_path.name, input_suffix, "calc.py", directory_name)
    slurm_filename = create_filename(input_file_path.name, input_suffix, "_submit.sh", directory_name)
    kwargs["pyscriptname"] = python_filename.split("/")[-1]
    kwargs["jobname"] = python_filename.split("/")[-1]
    create_single_mol_input_script(input_file_path.name, python_filename, kwargs.pop("mdengine", "GROMACS"), **kwargs)
    create_slurm_script(slurm_filename, **kwargs)

def copy_input_file(input_filename, calc_directory):
    ""
    calc_filename = shutil.copy(input_filename, calc_directory)
    return calc_filename
    

def create_directory(dir_name):
    ""
    if not os.path.isdir(dir_name):
        os.mkdir(dir_name)
    
def create_single_mol_input_script(input_filename, out_filename, md_engine, **kwargs):
    ""
    if md_engine == "GROMACS":
        grompy.create_gromacs_run_script(input_filename, out_filename, **kwargs)
    elif md_engine == "OPENMM":
        simulation_settings = kwargs.pop("simulation_settings", {})
        calculation_details = kwargs.pop("calculation_details", {})
        openmmpy.create_openmm_run_script(input_filename, out_filename,
                                          simulation_settings, calculation_details,
                                          **kwargs)
    

def create_slurm_script(output_filename, **kwargs):
    ""
    return slurmwriter.create_slurm_file(output_filename, **kwargs)
    
def create_filename(input_filename, existing_suffix, new_suffix, directory):
    ""
    new_filename = input_filename.replace(existing_suffix, "") + new_suffix
    return (pathlib.Path(directory) /new_filename).as_posix()