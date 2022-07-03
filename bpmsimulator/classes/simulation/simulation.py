# -*- coding: utf-8 -*-
"""

Class for System object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
from openmm import app
from openmm import unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class Simulation(object):
    """Simulation object"""

    def __init__(
        self,
        system,
        integrator,
        temperature=300,
        platform=None,
        platformProperties=None,
    ):
        """Initialise new simulation object.

        Returns
        -------
        None.

        """
        self._system = system
        self._integrator = integrator
        self._temperature = temperature
        self._platform = platform
        self._platform_properties = platformProperties
        self._openmm_simulation = self._create_simulation()
        self._velocities_set = False

    @property
    def system(self):
        """"""
        return self._system

    @property
    def integrator(self):
        """"""
        return self._integrator

    @property
    def temperature(self):
        """"""
        return self._temperature

    @property
    def topology(self):
        """"""
        return self.system.topology

    @property
    def openmmsystem(self):
        """"""
        return self.system.openmmsystem

    @property
    def openmm_simulation(self):
        """"""
        return self._openmm_simulation

    @property
    def platform(self):
        """"""
        return self._platform

    @property
    def platform_properties(self):
        """"""
        return self._platform_properties

    def _create_simulation(self):
        """"""
        LOGGER.debug(
            "Topology: %s\n System: %s\n Integrator: %s\n",
            self.topology,
            self.system.openmmsystem,
            self.integrator,
        )
        LOGGER.info(
            "Platform: %s\n Platform properties: %s",
            self.platform.getName(),
            self.platform_properties,
        )
        simulation = app.Simulation(
            self.topology,
            self.system.openmmsystem,
            self.integrator,
            platform=self.platform,
            platformProperties=self.platform_properties,
        )
        LOGGER.info(
            "Periodicboundary conditions: %s",
            simulation.system.getDefaultPeriodicBoxVectors(),
        )
        self._set_positions(simulation)
        context_state = simulation.context.getState(
            getPositions=True, getVelocities=True
        )
        LOGGER.debug("particle_positions in creation: %s", context_state.getPositions())

        return simulation

    def _set_positions(self, simulation):
        """"""
        simulation.context.setPositions(self.system.ordered_positions)

    def minimize(self, maxIterations=1000):
        """"""
        context_state = self.openmm_simulation.context.getState(
            getPositions=True, getVelocities=True, getForces=True, getEnergy=True
        )
        LOGGER.debug("particle_positions pre minimze: %s", context_state.getPositions())
        LOGGER.debug(
            "particle energies pre minimze: %s", context_state.getPotentialEnergy()
        )
        try:
            self.openmm_simulation.minimizeEnergy(
                tolerance=1 * unit.kilojoule_per_mole, maxIterations=maxIterations
            )
        except Exception as exception:
            self._set_positions(self.openmm_simulation)
            self.openmm_simulation.minimizeEnergy(
                tolerance=1 * unit.kilojoule_per_mole, maxIterations=maxIterations
            )
        LOGGER.info("Energy minimization of system is complete.")

    def add_reporter(self, reporter):
        """"""
        self.openmm_simulation.reporters.append(reporter)

    def set_velocities(self):
        """"""
        if not self._velocities_set:
            self.openmm_simulation.context.setVelocitiesToTemperature(
                self.temperature * unit.kelvin
            )
            self._velocities_set = True

    def equilibrate_simulation(self, equil_steps, equil_stepsize=0.002):
        """"""
        self.set_velocities()
        LOGGER.info("Equilibrating...")
        context_state = self.openmm_simulation.context.getState(
            getPositions=True, getVelocities=True
        )
        LOGGER.debug("particle_positions pre_equil: %s", context_state.getPositions())
        LOGGER.debug("particle_velocities pre_equil: %s", context_state.getVelocities())
        LOGGER.info("Updating step size to %f ps", equil_stepsize)
        original_step_size = self.integrator.getStepSize()
        self.openmm_simulation.integrator.setStepSize(equil_stepsize)
        LOGGER.debug(
            "OpenMM simulation step size: %f",
            self.openmm_simulation.integrator.getStepSize(),
        )
        self.openmm_simulation.step(equil_steps)
        context_state = self.openmm_simulation.context.getState(
            getPositions=True, getVelocities=True, getForces=True, getEnergy=True
        )
        LOGGER.debug("particle_positions pre_equil: %s", context_state.getPositions())
        LOGGER.debug("particle_velocities pre_equil: %s", context_state.getVelocities())
        LOGGER.debug(
            "particle_potential energies  post_equil: %s",
            context_state.getPotentialEnergy(),
        )
        LOGGER.debug("particle forces post equil: %s", context_state.getForces())
        LOGGER.info("Updating step size back to that in simulation integrator.")
        LOGGER.info("Integrator step size: %s", self.integrator.getStepSize())
        LOGGER.info("Original Integrator step size: %s", original_step_size)
        self.openmm_simulation.integrator.setStepSize(original_step_size)
        LOGGER.info(
            "OpenMM simulation step size: %s",
            self.openmm_simulation.integrator.getStepSize(),
        )

    def run_production(self, ntimesteps):
        """"""
        LOGGER.info("Running Production...")
        self.openmm_simulation.step(ntimesteps)
