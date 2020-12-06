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

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


DEFAULT_INTEGRATOR = mm.LangevinIntegrator()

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

    @property
    def system(self):
        ""
        return self._system
    
    @property
    def integrator(self):
        ""
        return self._integrator
    

    @property
    def topology(self):
        ""
        self.
    
    @property
    def openmmsystem(self):
        ""
        self._system.openmmsystem
        
    @property
    def openmm_simulation(self):
        ""
        return self._openmm_simulation
        
    def _create_simulation(self):
        ""
    
    def minimise(self):
        ""
        
    def add_reporter(self, reporter):
        ""
        
    def set_velocities(self):
        ""
        
    def equilibrate_simulation(self, equil_steps):
        ""
        
    def run_production(simulation, ntimesteps):
        ""