# -*- coding: utf-8 -*-
"""
Script containing argassembler test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import bpmsimulationrunner.utils.systemcaller as systemcaller

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class SystemCallerTestCase(unittest.TestCase):
    """Test Case for system caller methods."""
    def test_call_program(self):
        """Test expected output is returned for call.

        Returns
        -------
        None.

        """
        expected_outstring ="example output\n"
        actual_process = systemcaller.call_program(["echo", "example output"])
        self.assertEqual(expected_outstring, actual_process.stdout.decode("UTF-8"))
        self.assertEqual(0, actual_process.returncode)