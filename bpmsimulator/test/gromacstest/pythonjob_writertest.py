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
    def test_create_gromacs_run_script(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        python_job_writer.create_gromacs_run_script(self.input_filename, self.output_filename,
                                                    mdpfiles={"test":"filename"})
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
                                                                      mdpfiles={"test":"filename"})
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
import bpmsimulator.utils.systemcaller as systemcaller
from subprocess import CalledProcessError
#System specific modules
import bpmsimulator.gromacs.singlemolrunner as singlemolrunner

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)

GROMACS_CALL = "gmx"
TOP_FILENAME = "polymer.top"
INPUT_FILENAME = "Nup49_lowcharge.txt"
INPUT_TYPE = "AAstring"
ION_CONC = 150
TEMPERATURE = 300
MDP_FILES = {'test': 'filename'}
KWARGS = {'protein_type': '1BPA'}

'''
        actual_section = python_job_writer.generate_setup_section(self.input_filename,
                                                                  mdpfiles={"test":"filename"})
        self.assertMultiLineEqual(expected_section, actual_section)
    def test_generate_sys_assembly_section(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_section = """GROMACS_CALLS = singlemolrunner.create_full_commands_from_input_structure(INPUT_FILENAME,
                                                                          INPUT_TYPE,
                                                                          top_filename=TOP_FILENAME,
                                                                          gmx_call=GROMACS_CALL,
                                                                          ion_conc=ION_CONC,
                                                                          temperature=TEMPERATURE,
                                                                          mdpfiles=MDP_FILES,
                                                                          **KWARGS)

STATUS_LOGGER.info("GROMACS calls:")
STATUS_LOGGER.info(GROMACS_CALLS)
"""
        actual_section = python_job_writer.generate_sys_assembly_section()
        self.assertMultiLineEqual(expected_section, actual_section)
    def test_generate_calculation_section(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_section = """

try:
    STATUS_LOGGER.info("Setup complete, starting calculations")
    editconf_call = systemcaller.call_program(GROMACS_CALLS["editconf"])
    STATUS_LOGGER.info("Completed editconf step errors:\\n%s", editconf_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed editconf step:\\n%s", editconf_call.stdout.decode("UTF-8"))
    em_grompp_call = systemcaller.call_program(GROMACS_CALLS["em_grompp"])
    STATUS_LOGGER.info("Completed EM GROMPP step errors:\\n%s", em_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EM GROMPP step:\\n%s", em_grompp_call.stdout.decode("UTF-8"))
    em_mdrun_call = systemcaller.call_program(GROMACS_CALLS["em_mdrun"])
    STATUS_LOGGER.info("Completed EM MDRUN step errors:\\n%s", em_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EM MDRUN step:\\n%s", em_mdrun_call.stdout.decode("UTF-8"))
    eq_grompp_call = systemcaller.call_program(GROMACS_CALLS["eq_grompp"])
    STATUS_LOGGER.info("Completed EQ GROMPP step errors:\\n%s", eq_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EQ GROMPP step:\\n%s", eq_grompp_call.stdout.decode("UTF-8"))
    eq_mdrun_call = systemcaller.call_program(GROMACS_CALLS["eq_mdrun"])
    STATUS_LOGGER.info("Completed EQ MDRUN step errors:\\n%s", eq_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed EQ MDRUN step:\\n%s", eq_mdrun_call.stdout.decode("UTF-8"))
    md_grompp_call = systemcaller.call_program(GROMACS_CALLS["md_grompp"])
    STATUS_LOGGER.info("Completed MD GROMPP step errors:\\n%s", md_grompp_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed MD GROMPP step:\\n%s", md_grompp_call.stdout.decode("UTF-8"))
    md_mdrun_call = systemcaller.call_program(GROMACS_CALLS["md_mdrun"])
    STATUS_LOGGER.info("Completed MD MDRUN step errors:\\n%s", md_mdrun_call.stderr.decode("UTF-8"))
    STATUS_LOGGER.info("Completed MD MDRUN step:\\n%s", md_mdrun_call.stdout.decode("UTF-8"))
except CalledProcessError as err:
    STATUS_LOGGER.error("Error when running command, Calculation stopped.")
    STATUS_LOGGER.info("Error: %s", err)
    
finally:
    STATUS_LOGGER.info("Process exit")
"""
        actual_section = python_job_writer.generate_calculation_section()
        self.assertMultiLineEqual(expected_section, actual_section)