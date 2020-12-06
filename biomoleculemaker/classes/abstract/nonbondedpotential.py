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

    @abstractmethod
    def add_exclusion(self, particle1, particle2):
        """Add Exclusion to potential to ignore interactions between particles.

        Parameters
        ----------
        particle1 : particle
            First particle.
        particle2 : particle
            Second particle.

        Returns
        -------
        None.

        """