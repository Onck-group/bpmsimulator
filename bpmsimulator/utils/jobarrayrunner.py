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
    ""
    file_contents = create_python_file_contents(**kwargs)
    with open(output_filename, "w") as out_file:
        out_file.write(file_contents)
    return 0
    
def create_python_file_contents(**kwargs):
    ""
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
    ""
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
from dask.distributed import LocalCluster, Client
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
    return f"""def main():
    ""
    compute_simulations(DIRECTORY,PATTERN, **KWARGS)


if __name__ == "__main__":
    client = Client(LocalCluster(processes=True, n_workers={n_workers}, threads_per_worker=1,
                                 memory_limit="{memory_limit} GiB"))
    main()
"""
    

def run_simulation(simulation_py, **kwargs):
    ""
    call_args = create_simulation_call_args(simulation_py, **kwargs)
    process_commands = {
        "cwd":simulation_py.parent,
        "shell":True,
        "stdout": simulation_py.name.replace("py", "log"),
        "stderr": simulation_py.name.replace("py", "log"),
        }
    
    return systemcaller.call_program(call_args, capture_output=False, **process_commands)

def create_simulation_call_args(simulation_py, **kwargs):
    ""
    
    return [
        "python",
        simulation_py.name,
        ]
    