# -*- coding: utf-8 -*-
"""
Write Slurm submission script for job.

:Authors:
    Mark Driver <mdd31>
"""

import logging

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_slurm_file(output_filename, **kwargs):
    """"""
    file_contents = create_slurm_file_contents(**kwargs)
    with open(output_filename, "w") as out_file:
        out_file.write(file_contents)
    return 0


def create_slurm_file_contents(**kwargs):
    """"""
    file_contents = write_slurm_section(**kwargs)
    file_contents += write_modules_and_envsetup(
        kwargs.get("modules", []), kwargs.get("environment", "1bpa")
    )
    file_contents += write_python_call(
        kwargs.get("pyscriptname"),
        auto_requeue=kwargs.get("autorequeue", True),
        mpirun=kwargs.get("mpirun", False),
        slurm_args=kwargs,
    )
    return file_contents


def write_slurm_section(**kwargs):
    """"""

    slurm_block = """#!/bin/bash
#SBATCH --time={time}
#SBATCH --nodes={nodes}
#SBATCH --ntasks-per-node={ntaskspernode}
#SBATCH --job-name={jobname}
#SBATCH --mail-type={mailtype}
#SBATCH --partition={partition}
""".format(
        time=kwargs.get("walltime"),
        nodes=kwargs.get("nodes", 1),
        ntaskspernode=kwargs.get("ntaskspernode", 1),
        jobname=kwargs.get("jobname"),
        mailtype=kwargs.get("mailtype"),
        partition=kwargs.get("partition"),
    )
    return slurm_block


def write_modules_and_envsetup(modules, environment):
    """"""

    modules_block = "source ~/.bashrc\n"
    for module in modules:
        modules_block += "module add {}\n".format(module)
    environment_block = """
source activate {}

""".format(
        environment
    )
    return modules_block + environment_block


def write_python_call(script_name, auto_requeue=True, mpirun=False, slurm_args={}):
    """"""
    log_name = script_name.replace(".py", ".log")
    if mpirun:
        nodes = slurm_args.get("nodes", 1)
        ntaskspernode = slurm_args.get("ntaskspernode", 1)
        n_workers = nodes * ntaskspernode
        py_line = f"mpirun -np {n_workers} python {script_name} &> {log_name}"
    else:
        py_line = f"python {script_name} &> {log_name}"
    requeue_line = (
        "sbatch --dependency=afternotok:${SLURM_JOBID} $0" if auto_requeue else ""
    )
    python_call_section = f"""
{requeue_line}

{py_line}

exit_code=$(tail -1  {log_name})
exit_code="${{exit_code: -1}}"

echo $exit_code
"""
    return python_call_section
