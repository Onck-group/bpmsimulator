# -*- coding: utf-8 -*-
"""

Class for PeriodicBoundaryconditions object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import math
import numpy as np
from openmm.vec3 import Vec3
from openmm import unit
import enum
import bpmsimulator.utils.concentrationutils as concentrationutils
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class PeriodicBoundaryConditions(object):
    """"""

    def __init__(self, initial_periodic_boundary, sim_type, **kwargs):
        """"""

        self._initial_periodic_boundary = initial_periodic_boundary
        self._sim_type = sim_type
        self._secondary_periodic_boundary = None

    def get_initial_pbcs(self):
        """"""
        # for use in initial simulation steps
        return self._initial_periodic_boundary

    def set_secondary_pbcs(self, **kwargs):
        """"""
        if self._sim_type == SimulationType.SINGLEMOL:
            periodic_boundary = self._initial_periodic_boundary
        elif self._sim_type == SimulationType.DROPLET:
            number_of_species = kwargs.get("n_species", 100)
            target_concentration = kwargs.get("target_conc", 200.0 * unit.micromolar)
            if isinstance(target_concentration, float):
                target_concentration = target_concentration * unit.micromolar
            elif isinstance(target_concentration, int):
                target_concentration = float(target_concentration) * unit.micromolar
            periodic_boundary = concentrationutils.get_required_periodic_boundary(
                target_concentration, number_of_species
            )
        elif self._sim_type == SimulationType.SLAB:
            scale_factor = kwargs.get("scale_factor", 10)
            periodic_boundary = (
                self._initial_periodic_boundary.generate_extended_boundary(
                    "x", "z", scale_factor
                )
            )

        if self._secondary_periodic_boundary is None:
            self._secondary_periodic_boundary = periodic_boundary
        else:
            LOGGER.warn(f"overwriting secondary PBCs")
            LOGGER.info(
                f"original: {self._secondary_periodic_boundary} new: {periodic_boundary}"
            )
            self._secondary_periodic_boundary = periodic_boundary

    def get_secondary_pbcs(self, **kwargs):
        """"""
        # for use after box expansion/contraction in multi-molecule simulations- default to initial for single molecule
        if self._secondary_periodic_boundary is None:
            self.set_secondary_pbcs(**kwargs)
            return self._secondary_periodic_boundary
        else:

            return self._secondary_periodic_boundary


class SimulationType(enum.Flag):
    """Enum of different types of periodic boundary conditions required for the simulation.

    This informs the information that is returned for different system calls
    on the PeriodicBoundaryConditions class.
    """

    SINGLEMOL = 1
    DROPLET = 2
    SLAB = 3
