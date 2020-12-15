# -*- coding: utf-8 -*-
"""

Class for System object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import simtk.openmm as mm
from simtk.openmm import app
from simtk import unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class Simulation(object):
    """Simulation object"""
    
    
    def __init__(self, system, integrator, temperature=300, platform = None,
                 platformProperties = None):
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
        ""
        return self._system
    
    @property
    def integrator(self):
        ""
        return self._integrator
    
    @property
    def temperature(self):
        ""
        return self._temperature

    @property
    def topology(self):
        ""
        return self.system.topology
    
    @property
    def openmmsystem(self):
        ""
        return self.system.openmmsystem
        
    @property
    def openmm_simulation(self):
        ""
        return self._openmm_simulation
    
    @property
    def platform(self):
        ""
        return self._platform
        
    @property
    def platform_properties(self):
        ""
        return self._platform_properties
    
    def _create_simulation(self):
        ""
        LOGGER.info("Topology: %s\n System: %s\n Integrator: %s\n",
                    self.topology, self.system.openmmsystem,
                    self.integrator)
        LOGGER.info("Platform: %s\n Platform properties: %s", self.platform.getName(), self.platform_properties)
        simulation = app.Simulation(self.topology, self.system.openmmsystem, self.integrator,
                                    platform=self.platform,
                                    platformProperties=self.platform_properties)
        self._set_positions(simulation)
        context_state = simulation.context.getState(getPositions=True, getVelocities=True)
        LOGGER.info("particle_positions in creation: %s", context_state.getPositions())
        
        return simulation
        
    
    def _set_positions(self, simulation):
        ""
        simulation.context.setPositions(self.system.ordered_positions)
    
    def minimize(self, maxIterations = 1000):
        ""
        context_state = self.openmm_simulation.context.getState(getPositions=True, getVelocities=True,
                                                                getForces=True,getEnergy=True)
        LOGGER.info("particle_positions pre minimze: %s", context_state.getPositions())
        LOGGER.info("particle energies pre minimze: %s", context_state.getPotentialEnergy())
        try:
            self.openmm_simulation.minimizeEnergy(maxIterations=maxIterations)
        except Exception as exception:
            if exception.args == ("Particle coordinate is nan",):
                self._set_positions(self.openmm_simulation)
                self.openmm_simulation.minimizeEnergy(maxIterations=maxIterations)
            else:
                raise exception
        LOGGER.info("Energy minimization of system is complete.")
        
    def add_reporter(self, reporter):
        ""
        self.openmm_simulation.reporters.append(reporter)
        
    def set_velocities(self):
        ""
        if not self._velocities_set:
            self.openmm_simulation.context.setVelocitiesToTemperature(self.temperature*unit.kelvin)
            self._velocities_set = True
        
        
    def equilibrate_simulation(self, equil_steps):
        ""
        self.set_velocities()
        LOGGER.info('Equilibrating...')
        context_state = self.openmm_simulation.context.getState(getPositions=True, getVelocities=True)
        LOGGER.info("particle_positions pre_equil: %s", context_state.getPositions())
        LOGGER.info("particle_velocities pre_equil: %s", context_state.getVelocities())
        self.openmm_simulation.step(equil_steps)
        context_state = self.openmm_simulation.context.getState(getPositions=True, getVelocities=True,
                                                                getForces=True, getEnergy=True)
        LOGGER.info("particle_positions pre_equil: %s", context_state.getPositions())
        LOGGER.info("particle_velocities pre_equil: %s", context_state.getVelocities())
        LOGGER.info("particle_potential energies  post_equil: %s", context_state.getPotentialEnergy())
        LOGGER.info("particle forces post equil: %s", context_state.getForces())
        
    def run_production(self,ntimesteps):
        ""
        LOGGER.info('Running Production...')
        self.openmm_simulation.step(ntimesteps)