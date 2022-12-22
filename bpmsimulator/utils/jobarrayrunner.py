# -*- coding: utf-8 -*-
"""
Make job and python files for calculations.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from bpmsimulator.utils import systemcaller


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


def create_jobarray_python_file(output_filename, **kwargs):
    """"""
    file_contents = create_python_file_contents(**kwargs)
    with open(output_filename, "w") as out_file:
        out_file.write(file_contents)
    return 0


def create_python_file_contents(**kwargs):
    """"""
    file_contents = create_setup(**kwargs)
    file_contents += """
def compute_simulations(directory, pattern, **kwargs):
    ""
    py_files = pathlib.Path(directory).glob(pattern)
    simulations = [dask.delayed(jobarrayrunner.run_simulation)(simulation_py.absolute(), **kwargs) for simulation_py in py_files]
    LOGGER.info(f"Found {len(simulations)} simulations. Computing.")
    dask.compute(*simulations)

"""
    file_contents += create_main(**kwargs)

    return file_contents


def create_setup(**kwargs):
    """"""
    directory = kwargs.get("directory", "./")
    pattern = kwargs.get("pattern", "*/*_calc.py")
    KWARGS = kwargs.get("kwargs", {})
    return f'''# -*- coding: utf-8 -*-
"""
Script for running simulation in batches using dask

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import dask
from dask import config as cfg

cfg.set({{"distributed.scheduler.worker-ttl": "30 minutes"}})
from dask.distributed import Client
from dask_jobqueue import SLURMCluster
from bpmsimulator.utils import jobarrayrunner

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

DIRECTORY = "{directory}"
PATTERN = "{pattern}"
KWARGS = {KWARGS}
'''


def create_main(**kwargs):
    ""
    nodes=kwargs.get("nodes", 1)
    ntaskspernode = kwargs.get("ntaskspernode", 1)
    n_workers = nodes * ntaskspernode
    memory_limit = kwargs.get("memory_limit", 2)
    walltime = kwargs.get("walltime", "00-02:00:00")
    
    partition = kwargs.get("partition", "regular")
    return f"""def main():
    ""
    compute_simulations(DIRECTORY,PATTERN, **KWARGS)


if __name__ == "__main__":
    cluster = SLURMCluster(cores=1,
                       processes=1,
                       memory="{memory_limit} GiB",
                       walltime="{walltime}",
                       queue="{partition}",
                       name="project-${{JOB_ID}}",
                       local_directory=pathlib.Path(__file__).parent.as_posix(),
                       job_extra_directives=["--array=0-{n_workers-1}",
                                  "--requeue"],
                       job_script_prologue=[
        "JOB_ID=${{SLURM_ARRAY_JOB_ID}}_${{SLURM_ARRAY_TASK_ID}}",],
    )
    cluster.scale(jobs=1)
    client = Client(cluster)
    main()
"""


def run_simulation(simulation_py, **kwargs):
    """"""
    call_args = create_simulation_call_args(simulation_py, **kwargs)
    LOGGER.info(f"Running: {simulation_py}")
    process_commands = {
        "cwd": simulation_py.parent,
        "shell": True,
        "capture_output" : True
        # "stdout": open(simulation_py.parent / simulation_py.name.replace("py", "log"), "w"),
        # "stderr": open(simulation_py.parent / simulation_py.name.replace("py", "log"), "w"),
    }

    process_call = systemcaller.call_program(call_args, **process_commands)
    return 0


def create_simulation_call_args(simulation_py, **kwargs):
    """"""
    log_file = simulation_py.name.replace(".py", "bash.log")
    bash_file = simulation_py.name.replace("calc.py", "submit.sh")
    return [f"bash {bash_file} &> {log_file}"]
