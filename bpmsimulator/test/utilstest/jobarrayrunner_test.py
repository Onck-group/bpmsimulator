# -*- coding: utf-8 -*-
"""
Script containing jobmaker test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest import mock
from unittest.mock import patch, mock_open
import pathlib
import os
import pytest
from bpmsimulator.utils import jobarrayrunner

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


class JobMakerTestCase(unittest.TestCase):
    """JobMakerTestCase"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_py_file = (
            (parent_directory / "resources/examplebatchrunner.py").absolute().as_posix()
        )
        self.slurm_input_args = {
            "walltime": "02-00:00:00",
            "nodes": 1,
            "ntaskspernode": 1,
            "jobname": "Nup49_lowcharge_calc.py",
            "mailtype": "ALL",
            "partition": "shortq",
            "pyscriptname": "Nup49_lowcharge_calc.py",
            "modules": ["gmx"],
            "nthreads": 1,
        }
        self.actual_py_file = "actual_batchrunner.py"
        self.log_file = (
            (parent_directory / "resources/examplebatchrunner.log").absolute().as_posix()
        )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if pathlib.Path(self.actual_py_file).is_file():
            os.remove(self.actual_py_file)
        if pathlib.Path(self.log_file).is_file():
            os.remove(self.log_file)

    @patch("bpmsimulator.utils.jobarrayrunner.open", new_callable=mock_open)
    def test_create_jobarray_python_file(self, openmock):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        jobarrayrunner.create_jobarray_python_file(
            self.actual_py_file, ntaskspernode=56, partition="shortq"
        )
        LOGGER.debug(openmock().write.call_args)
        with open(self.expected_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    def test_create_python_file_contents(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        actual_contents = jobarrayrunner.create_python_file_contents(
            ntaskspernode=56, partition="shortq"
        )
        with open(self.expected_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_setup(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        expected_setup = '''# -*- coding: utf-8 -*-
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
'''
        actual_setup = jobarrayrunner.create_setup()
        self.assertMultiLineEqual(expected_setup, actual_setup)

    def test_create_main(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        expected_main = """def main():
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
"""
        actual_main = jobarrayrunner.create_main(ntaskspernode=56, partition="shortq")
        self.assertMultiLineEqual(expected_main, actual_main)

    @mock.patch("subprocess.run")
    def test_run_simulation(self, mock_run):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        run_mock = mock.Mock()
        mock_run.return_value = run_mock
        
        jobarrayrunner.run_simulation(pathlib.Path(self.expected_py_file),)
        self.assertTrue(mock_run.called)
        expected_args = mock.call(
            ["bash examplebatchrunner.py &> examplebatchrunnerbash.log"],
            capture_output=True,
            cwd=pathlib.Path(self.expected_py_file).parent,
            shell=True,
            # stderr=(pathlib.Path(self.expected_py_file).parent /'examplebatchrunner.log').as_posix(),
            # stdout=(pathlib.Path(self.expected_py_file).parent /'examplebatchrunner.log').as_posix(),
        )
        self.assertEqual(expected_args.args, mock_run.call_args[0])
        for kw_name, kw_val in expected_args.kwargs.items():
            if kw_name == "stderr" or kw_name == "stdout":
                self.assertEqual(kw_val, mock_run.call_args[1][kw_name].name)
            else:
                self.assertEqual(kw_val, mock_run.call_args[1][kw_name])

    def test_create_simulation_call_args(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        expected_args = ["bash examplebatchrunner.py &> examplebatchrunnerbash.log"]

        self.assertListEqual(expected_args, jobarrayrunner.create_simulation_call_args(pathlib.Path(self.expected_py_file)))

