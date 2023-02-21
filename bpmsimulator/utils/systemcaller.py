# -*- coding: utf-8 -*-
"""
Calls system programs with subprocess.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import subprocess

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def call_program(call_args, capture_output=True, **kwargs):
    """"""
    return subprocess.run(call_args, capture_output=capture_output, **kwargs)
