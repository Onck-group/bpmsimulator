# -*- coding: utf-8 -*-
"""
NonbondedPotential abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class NonBondedPotential(ABC):
    """Non-bonded Potential Abstract class."""

