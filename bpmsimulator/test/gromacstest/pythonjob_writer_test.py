# -*- coding: utf-8 -*-
"""
Script containing python job writer test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import bpmsimulator.gromacs.pythonjob_writer as python_job_writer
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import OnebpaNonbondedPotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class PythonJobWriterTestCase(unittest.TestCase):
    """Python job writer test case."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_file = (parent_directory / "resources/examplegromacssinglemol.py").absolute().as_posix()
        self.expected_custom_potential_file = (parent_directory / "resources/examplegromacscustompotential.py").absolute().as_posix()
        self.input_filename = "Nup49_lowcharge.txt"
        self.output_filename = "Nup49_lowchargecalc.py"
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.output_filename):
            os.remove(self.output_filename)
        del self.output_filename
        del self.expected_file
        del self.input_filename
    def test_create_gromacs_run_script_custom_potential(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        python_job_writer.create_gromacs_run_script(self.input_filename, self.output_filename,
                                                    mdpfiles={"test":"filename"},
                                                    protein_type='1BPA',
                                                    potentials={"NONBONDED":OnebpaNonbondedPotential(150, 300)})
        with open(self.output_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_custom_potential_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_gromacs_run_script(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        python_job_writer.create_gromacs_run_script(self.input_filename, self.output_filename,
                                                    mdpfiles={"test":"filename"},
                                                    protein_type='1BPA',
                                                    nthreads=1)
        with open(self.output_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_generate_gromacs_run_data(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        actual_contents = python_job_writer.generate_gromacs_run_data(self.input_filename,
                                                                      mdpfiles={"test":"filename"},
                                                                      protein_type='1BPA',
                                                                      nthreads=1)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_generate_setup_section(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_section = '''# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
import bpmsimulator.gromacs.simulationrunner as simulationrunner
import bpmsimulator.classes.potential as potential

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

SIM_TYPE = "singlemol"
GROMACS_CALL = "gmx"
TOP_FILENAME = "polymer.top"
INPUT_FILENAME = "Nup49_lowcharge.txt"
INPUT_TYPE = "AAstring"
ION_CONC = 150
TEMPERATURE = 300
KWARGS = {'mdpfiles': {'test': 'filename'}, 'protein_type': '1BPA'}

'''
        actual_section = python_job_writer.generate_setup_section(self.input_filename,
                                                                  mdpfiles={"test":"filename"},
                                                                  protein_type='1BPA')
        self.assertMultiLineEqual(expected_section, actual_section)
    def test_generate_simulation_section(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_section = """return_code = simulationrunner.run_simulation(SIM_TYPE,
                                                              INPUT_FILENAME,
                                                              INPUT_TYPE,
                                                              top_filename=TOP_FILENAME,
                                                              gmx_call=GROMACS_CALL,
                                                              ion_conc=ION_CONC,
                                                              temperature=TEMPERATURE,
                                                              **KWARGS)

LOGGER.info("simulation return code: %s", return_code)

"""
        actual_section = python_job_writer.generate_simulation_section()
        self.assertMultiLineEqual(expected_section, actual_section)