# -*- coding: utf-8 -*-
"""
Script for running simulation in batches using dask

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import dask
from dask import config as cfg

cfg.set({"distributed.scheduler.worker-ttl": "30 minutes"})
from dask.distributed import Client
from dask_jobqueue import SLURMCluster
from bpmsimulator.utils import jobarrayrunner

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

DIRECTORY = "./"
PATTERN = "*/*_calc.py"
KWARGS = {}

def compute_simulations(directory, pattern, **kwargs):
    ""
    py_files = pathlib.Path(directory).glob(pattern)
    simulations = [dask.delayed(jobarrayrunner.run_simulation)(simulation_py.absolute(), **kwargs) for simulation_py in py_files]
    LOGGER.info(f"Found {len(simulations)} simulations. Computing.")
    dask.compute(*simulations)

def main():
    ""
    compute_simulations(DIRECTORY,PATTERN, **KWARGS)


if __name__ == "__main__":
    cluster = SLURMCluster(cores=1,
                       processes=1,
                       memory="2 GiB",
                       walltime="00-02:00:00",
                       queue="shortq",
                       name="project-${JOB_ID}",
                       local_directory=pathlib.Path(__file__).parent.as_posix(),
                       job_extra_directives=["--array=0-55",
                                  "--requeue"],
                       job_script_prologue=[
        "JOB_ID=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}",],
    )
    cluster.scale(jobs=1)
    client = Client(cluster)
    main()
