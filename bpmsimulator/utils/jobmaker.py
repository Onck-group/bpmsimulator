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
from bpmsimulator.utils import jobarrayrunner

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


def create_array_submission(holding_directory, output_filename_stem, **kwargs):
    """
    create a file using batch submit, and also srun individual subcomponents.

    Returns
    -------
    None.

    """

    python_filename = create_filename(
        output_filename_stem, "", "_calc.py", holding_directory
    )
    slurm_filename = create_filename(
        output_filename_stem, "", "_submit.sh", holding_directory
    )
    LOGGER.debug(f"{python_filename}")
    slurm_args = kwargs.pop("SLURM_ARGS", {})
    LOGGER.debug(f"slurm: {slurm_args}")
    slurm_args["pyscriptname"] = python_filename.split("/")[-1]
    slurm_args["jobname"] = python_filename.split("/")[-1]
    slurm_args["autorequeue"] = False
    LOGGER.info("python filename: %s", python_filename)
    jobarrayrunner.create_jobarray_python_file(python_filename, **kwargs, **slurm_args)
    slurm_args.update({
        "ntaskspernode":1,
        "nodes":1,
        "walltime": kwargs.get("runnerwalltime", "02-00:00:00")
        })
    create_slurm_script(slurm_filename, **slurm_args)


def create_batch_submit(
    holding_directory, submitfilenamepattern="*/*_submit.sh", outfile="job_submit.sh",
    n_sims=None
):
    """Create batch submit file for all jobs.


    Parameters
    ----------
    holding_directory : str or Path
        Directory containing individual simulations nested inside.
    submitfilenamepattern : str, optional
        submit script names for individual calculations. The default is "*/*_submit.sh".
    outfile : str, optional
        outputfile name. The default is "job_submit.sh".

    Returns
    -------
    None.

    """
    holdingdir = pathlib.Path(holding_directory)
    SUBMIT_SCRIPTS = holdingdir.glob(submitfilenamepattern)
    LOGGER.info("creating batch submit")
    file_contents = []
    for submit_script in SUBMIT_SCRIPTS:
        relative_path = "../" * (len(submit_script.parent.parents))
        submit_block = f"""cd {submit_script.parent}
chmod +x {submit_script.name}
sbatch {submit_script.name}
cd {relative_path}
sleep 2
"""
        file_contents.append(submit_block)
    
    if n_sims is None:
        write_bash_submit_file(outfile, file_contents)
    else:
        sim_chunks = [file_contents[slice(i, i+n_sims, 1)] for i in range(0, len(file_contents), n_sims)]
        for i, sim_chunk in enumerate(sim_chunks):
            write_bash_submit_file(outfile.replace('.sh',f'{i}.sh'), sim_chunk)


def write_bash_submit_file(outfile, file_contents):
    ""
    with open(outfile, "w") as job_sub:
        job_sub.write("".join(file_contents))

def create_single_mol_job_folder(
    input_filename, input_suffix=".txt", holding_directory="calcdir", **kwargs
):
    """"""
    input_file_path = pathlib.Path(input_filename)
    directory_name = input_file_path.name.split(".")[0]
    holding_dir = create_directory(holding_directory)
    run_dir = create_directory((holding_dir / directory_name))
    input_file = copy_input_file(input_filename, run_dir)
    python_filename = create_filename(
        input_file_path.name, input_suffix, "_calc.py", run_dir
    )
    slurm_filename = create_filename(
        input_file_path.name, input_suffix, "_submit.sh", run_dir
    )
    slurm_args = kwargs.pop("SLURM_ARGS", {})
    slurm_args["pyscriptname"] = python_filename.split("/")[-1]
    slurm_args["jobname"] = python_filename.split("/")[-1]
    LOGGER.info("python filename: %s", python_filename)
    if "gmx_call" in slurm_args.keys():
        kwargs.update({"gmx_call": slurm_args["gmx_call"]})
    kwargs.update(
        {"nthreads": slurm_args.get("nthreads", slurm_args.get("ntaskspernode", 1))}
    )
    create_single_mol_input_script(
        input_file_path.name,
        python_filename,
        kwargs.pop("mdengine", "GROMACS"),
        **kwargs,
    )

    create_slurm_script(slurm_filename, **slurm_args)


def create_droplet_job_folder(
    input_composition, input_name, holding_directory="calcdir", npt=True, **kwargs
):
    """"""
    directory_name = input_name.replace("/", "_")
    holding_dir = create_directory(holding_directory)
    run_dir = create_directory((holding_dir / directory_name))
    python_filename = create_filename(input_name, "", "_calc.py", run_dir)
    slurm_filename = create_filename(input_name, "", "_submit.sh", run_dir)
    slurm_args = kwargs.pop("SLURM_ARGS", {})
    slurm_args["pyscriptname"] = python_filename.split("/")[-1]
    slurm_args["jobname"] = python_filename.split("/")[-1]
    LOGGER.info("python filename: %s", python_filename)
    if "gmx_call" in slurm_args.keys():
        kwargs.update({"gmx_call": slurm_args["gmx_call"]})
    if npt:
        create_droplet_input_script(
            input_composition,
            python_filename,
            kwargs.pop("mdengine", "GROMACS"),
            **kwargs,
        )
    else:
        create_droplet_no_npt_input_script(
            input_composition,
            python_filename,
            kwargs.pop("mdengine", "GROMACS"),
            **kwargs,
        )
    create_slurm_script(slurm_filename, **slurm_args)


def create_slab_job_folder(
    input_composition, input_name, holding_directory="calcdir", **kwargs
):
    """"""
    directory_name = input_name.replace("/", "_")
    holding_dir = create_directory(holding_directory)
    run_dir = create_directory((holding_dir / directory_name))
    python_filename = create_filename(input_name, "", "_calc.py", run_dir)
    slurm_filename = create_filename(input_name, "", "_submit.sh", run_dir)
    slurm_args = kwargs.pop("SLURM_ARGS", {})
    slurm_args["pyscriptname"] = python_filename.split("/")[-1]
    slurm_args["jobname"] = python_filename.split("/")[-1]
    LOGGER.info("python filename: %s", python_filename)
    if "gmx_call" in slurm_args.keys():
        kwargs.update({"gmx_call": slurm_args["gmx_call"]})
    create_slab_input_script(
        input_composition, python_filename, kwargs.pop("mdengine", "GROMACS"), **kwargs
    )
    create_slurm_script(slurm_filename, **slurm_args)


def create_video_job_folder(
    input_composition, input_name, holding_directory="calcdir", **kwargs
):
    """"""
    directory_name = input_name.replace("/", "_")
    holding_dir = create_directory(holding_directory)
    run_dir = create_directory((holding_dir / directory_name))
    python_filename = create_filename(input_name, "", "_video_calc.py", run_dir)
    slurm_filename = create_filename(input_name, "", "_video_submit.sh", run_dir)
    slurm_args = kwargs.pop("SLURM_ARGS", {})
    slurm_args["pyscriptname"] = python_filename.split("/")[-1]
    slurm_args["jobname"] = python_filename.split("/")[-1]
    LOGGER.info("python filename: %s", python_filename)
    if "gmx_call" in slurm_args.keys():
        kwargs.update({"gmx_call": slurm_args["gmx_call"]})
    create_video_input_script(
        input_composition, python_filename, kwargs.pop("mdengine", "GROMACS"), **kwargs
    )
    create_slurm_script(slurm_filename, **slurm_args)

def create_lifetime_job_folder(
    input_composition, input_name, holding_directory="calcdir", **kwargs
):
    """"""
    directory_name = input_name.replace("/", "_")
    holding_dir = create_directory(holding_directory)
    run_dir = create_directory((holding_dir / directory_name))
    python_filename = create_filename(input_name, "", "_lifetime_calc.py", run_dir)
    slurm_filename = create_filename(input_name, "", "_lifetime_submit.sh", run_dir)
    slurm_args = kwargs.pop("SLURM_ARGS", {})
    slurm_args["pyscriptname"] = python_filename.split("/")[-1]
    slurm_args["jobname"] = python_filename.split("/")[-1]
    LOGGER.info("python filename: %s", python_filename)
    if "gmx_call" in slurm_args.keys():
        kwargs.update({"gmx_call": slurm_args["gmx_call"]})
    create_lifetime_input_script(
        input_composition, python_filename, kwargs.pop("mdengine", "GROMACS"), **kwargs
    )
    create_slurm_script(slurm_filename, **slurm_args)

def copy_input_file(input_filename, calc_directory):
    """"""
    calc_filename = shutil.copy(input_filename, calc_directory)
    return calc_filename


def create_directory(dir_name):
    """"""
    if not pathlib.Path(dir_name).is_dir():
        pathlib.Path(dir_name).mkdir(parents=True, exist_ok=True)
    return pathlib.Path(dir_name)


def create_droplet_input_script(
    input_composition, output_filename, md_engine, **kwargs
):
    """"""
    if md_engine == "GROMACS":
        grompy.create_gromacs_run_script(
            input_composition, output_filename, sim_type="droplet", **kwargs
        )


def create_droplet_no_npt_input_script(
    input_composition, output_filename, md_engine, **kwargs
):
    """"""
    if md_engine == "GROMACS":
        grompy.create_gromacs_run_script(
            input_composition, output_filename, sim_type="droplet_no_npt", **kwargs
        )


def create_slab_input_script(input_composition, output_filename, md_engine, **kwargs):
    """"""
    if md_engine == "GROMACS":
        grompy.create_gromacs_run_script(
            input_composition, output_filename, sim_type="slab", **kwargs
        )


def create_video_input_script(input_composition, output_filename, md_engine, **kwargs):
    """


    Parameters
    ----------
    input_composition : TYPE
        DESCRIPTION.
    output_filename : TYPE
        DESCRIPTION.
    md_engine : TYPE
        DESCRIPTION.
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    if md_engine == "GROMACS":
        grompy.create_gromacs_run_script(
            input_composition, output_filename, sim_type="video", **kwargs
        )

def create_lifetime_input_script(input_composition, output_filename, md_engine, **kwargs):
    """


    Parameters
    ----------
    input_composition : TYPE
        DESCRIPTION.
    output_filename : TYPE
        DESCRIPTION.
    md_engine : TYPE
        DESCRIPTION.
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    if md_engine == "GROMACS":
        grompy.create_gromacs_run_script(
            input_composition, output_filename, sim_type="lifetime", **kwargs
        )

def create_single_mol_input_script(input_filename, out_filename, md_engine, **kwargs):
    """"""
    if md_engine == "GROMACS":
        grompy.create_gromacs_run_script(input_filename, out_filename, **kwargs)
    elif md_engine == "OPENMM":
        LOGGER.info("OPENMM kwargs: %s", kwargs)
        simulation_settings = kwargs.pop("simulation_settings", {})
        calculation_details = kwargs.pop("calculation_details", {})
        openmmpy.create_openmm_run_script(
            input_filename,
            out_filename,
            simulation_settings,
            calculation_details,
        )


def create_slurm_script(output_filename, **kwargs):
    """Create SLURM script.

    Parameters
    ----------
    output_filename : TYPE
        DESCRIPTION.
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    return slurmwriter.create_slurm_file(output_filename, **kwargs)


def create_filename(input_filename, existing_suffix, new_suffix, directory):
    """"""
    new_filename = input_filename.replace(existing_suffix, "") + new_suffix
    return (pathlib.Path(directory) / new_filename).as_posix()
