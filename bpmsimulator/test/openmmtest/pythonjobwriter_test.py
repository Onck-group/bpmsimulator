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
import bpmsimulator.openmm.pythonjobwriter as pythonjobwriter

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class PythonJobWriterTestCase(unittest.TestCase):
    """Python job writer test case."""
    def setUp(self):
        """Set up before test.

        Returns
        -------
        None.

        """
        self.maxDiff =None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_file = (parent_directory / "resources/exampleopenmmsinglemol.py").absolute().as_posix()
        self.input_filename = "Example.txt"
        self.output_filename = "openmmjob.py"
        self.simulation_settings = {"ion_calc":150.0,"temperature":300.0,
                                    }
        self.calculation_details = {"ntimesteps":50000000}
    def tearDown(self):
        """Clean up after test.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.output_filename):
            os.remove(self.output_filename)
    def test_create_openmm_run_script(self):
        """Test expected information was written.

        Returns
        -------
        None.

        """
        pythonjobwriter.create_openmm_run_script(self.input_filename, self.output_filename, 
                                                 self.simulation_settings,
                                                 self.calculation_details)
        with open(self.output_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_generate_openmm_run_data(self):
        """Test expected information was written.

        Returns
        -------
        None.

        """
        expected_contents = '''# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
#System specific modules
import bpmsimulator.openmm.singlemolrunner as singlemolrunner

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)

INPUT_FILENAME = "Example.txt"
INPUT_TYPE = "AAstring"
SIMULATION_SETTINGS = {'ion_calc': 150.0, 'temperature': 300.0}
CALCULATION_SETTINGS = {'ntimesteps': 50000000}



PDB_FILE, SIMULATION = singlemolrunner.create_single_mol_sim_from_file(INPUT_FILENAME,
                                                                       **SIMULATION_SETTINGS)

singlemolrunner.run_simulation(SIMULATION, **CALCULATION_SETTINGS)
'''
        actual_contents = pythonjobwriter.generate_openmm_run_data(self.input_filename,
                                                                   self.simulation_settings,
                                                                   self.calculation_details)
        self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_generate_setup_section(self):
        """Test expected information was written.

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
#System specific modules
import bpmsimulator.openmm.singlemolrunner as singlemolrunner

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
#LOGGER for information from processing
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)

INPUT_FILENAME = "Example.txt"
INPUT_TYPE = "AAstring"
SIMULATION_SETTINGS = {'ion_calc': 150.0, 'temperature': 300.0}
CALCULATION_SETTINGS = {'ntimesteps': 50000000}


'''
        actual_section = pythonjobwriter.generate_setup_section(self.input_filename,
                                                                self.simulation_settings,
                                                                self.calculation_details)
        self.assertMultiLineEqual(expected_section, actual_section)
    def test_generate_sys_assembly_section(self):
        """Test expected information was written.

        Returns
        -------
        None.

        """
        expected_section = """
PDB_FILE, SIMULATION = singlemolrunner.create_single_mol_sim_from_file(INPUT_FILENAME,
                                                                       **SIMULATION_SETTINGS)
"""
        actual_section = pythonjobwriter.generate_sys_assembly_section()
        self.assertMultiLineEqual(expected_section, actual_section)
    def test_generate_calculation_section(self):
        """Test expected information was written.

        Returns
        -------
        None.

        """
        expected_section = """
singlemolrunner.run_simulation(SIMULATION, **CALCULATION_SETTINGS)
"""
        actual_section = pythonjobwriter.generate_calculation_section()
        self.assertMultiLineEqual(expected_section, actual_section)
