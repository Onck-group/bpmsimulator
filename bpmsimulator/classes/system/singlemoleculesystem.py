# -*- coding: utf-8 -*-
"""

Class for a single molecule system object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import simtk.openmm as mm
from simtk.openmm import app
from simtk import unit
from bpmsimulator.classes.abstract.systemcore import CoreSystem
from bpmsimulator.classes.periodboundary import PeriodicBoundary

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class SingleMoleculeSystem(CoreSystem):
    """System object"""
    
    
    def __init__(self,molecule, pbc_type="cubic"):
        """Initialise new system object.

        Returns
        -------
        None.

        """
        self._molecule = molecule
        self._periodic_boundaryconditions = self.calc_periodic_boundary(pbc_type)
        self._openmmsystem = self._create_openmmsystem()
    
    def calc_periodic_boundary(self, pbc_type):
        ""
        if pbc_type == "length":
            return PeriodicBoundary.from_polymer_length(len(self.molecule.monomers))
        elif pbc_type == "cubic":
            return PeriodicBoundary.from_molecule(self.molecule, 50.0)
        else:
            return None
    
    @property
    def molecules(self):
        ""
        return {self.molecule.name:self.molecule}
    
    @property
    def molecule(self):
        return self._molecule
    
    @property
    def periodic_boundaryconditions(self):
        ""
        return self._periodic_boundaryconditions

    @property
    def forces(self):
        ""
        return list(self.molecules.values())[0].potentials
        
    @property
    def bead_end_index(self):
        ""
        return list(self.molecules.values())[0].bead_index_range["end"]

    @property
    def positions(self):
        ""
        return list(self.molecules.values())[0].particle_positions
    
    @property
    def ordered_positions(self):
        """Ordered positions using quantities. 

        Returns
        -------
        list
            Simulation particle positions as simtk.unit.Quantity.

        """
        molecule_positions = list(self.molecules.values())[0].openmm_chain_positions
        return [molpos.in_units_of(unit.nanometer) for molpos in molecule_positions]
    
    @property
    def ordered_masses(self):
        """

        Returns
        -------
        list :
            Simulation particle masses as floats in Daltons.

        """
        return self.molecule.ordered_particle_masses
    
    @property
    def topology(self):
        ""
        return self.molecule.to_topology()
    
    
    def _create_openmmsystem(self):
        ""
        system = mm.System()
        self._update_particles(system)
        self._update_forces(system)
        self._update_periodic_boundary_conditions(system)
        return system
    
    def _update_particles(self, system):
        ""
        for bead_mass in self.ordered_masses:
            system.addParticle(bead_mass)
        
    def _update_forces(self,system):
        ""
        for force_type, force in self.forces.items():
            system.addForce(force.openmm_potential)
    
    def _update_periodic_boundary_conditions(self, system):
        ""
        system.setDefaultPeriodicBoxVectors(self.periodic_boundaryconditions.x_vector,
                                            self.periodic_boundaryconditions.y_vector,
                                            self.periodic_boundaryconditions.z_vector)
    
    @property
    def openmmsystem(self):
        ""
        return self._openmmsystem