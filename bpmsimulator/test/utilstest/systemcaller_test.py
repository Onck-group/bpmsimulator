# -*- coding: utf-8 -*-
"""
Script containing argassembler test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch
import bpmsimulator.utils.systemcaller as systemcaller

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)


class SystemCallerTestCase(unittest.TestCase):
    """Test Case for system caller methods."""

    @patch("bpmsimulator.utils.systemcaller.call_program", autospec=True)
    def test_call_program(self, mock_subproc_popen):
        """Test expected output is returned for call.

        Returns
        -------
        None.

        """
        actual_process = systemcaller.call_program(["echo", "example output"])
        LOGGER.debug(f"{mock_subproc_popen.call_args}")
        mock_subproc_popen.assert_called()
        mock_subproc_popen.assert_called_with(["echo", "example output"])
        
