# -*- coding: utf-8 -*-
"""

Class for a multi molecule system object.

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
from bpmsimulator.classes.abstract.extendedsystem import ExtendedSystem
from bpmsimulator.classes.periodboundary import PeriodicBoundary

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class MultiMoleculeSystem(CoreSystem,ExtendedSystem):
    """System object"""
    
    def __init__(self,potentials=None, molecules=None,box_length=None):
        """Initialise new system object.

        Returns
        -------
        None.

        """
        self._potentials = potentials
        self._molecules = {}
        self.add_molecules(molecules)
        self._periodic_boundaryconditions = self._calc_periodic_boundary(box_length)
        self._openmmsystem = self._create_openmmsystem()
    
    def _calc_periodic_boundary(self, box_length):
        ""
        if box_length:
            return PeriodicBoundary.from_specified_distance(box_length)
        else:
            return PeriodicBoundary.from_bead_positions(self.ordered_positions, 50.0)
    
    @property
    def molecules(self):
        ""
        return self._molecules
    
    def add_molecule(self, molecule, overwrite=False):
        """Require all molecules to use the same set of potentials.
        
        A copy of the molecule should be created with the shared potentials.

        Parameters
        ----------
        molecule : bpmsimulator.Molecule
            DESCRIPTION.

        Returns
        -------
        None.

        """
        LOGGER.info("molecule ID: %d", molecule.molecule_id)
        LOGGER.info("Existing moleculeIDs: %s", self.molecules.keys())
        id_start = self.bead_end_index +1 if self.bead_end_index != 0 else 0
        if molecule.molecule_id not in self.molecules.keys():
            molecule = molecule.create_copy(id_start=id_start, potentials=self.potentials)
            self._molecules.update({molecule.molecule_id: molecule})
            
        elif overwrite:
            molecule = molecule.create_copy(id_start=id_start, potentials=self.potentials)
            self._molecules.update({molecule.molecule_id: molecule})
        else:
            raise ValueError("Molecule with this ID alreaedy exists in this system.")
        
    def add_molecules(self, molecules):
        ""
        for molecule in molecules:
            self.add_molecule(molecule)
            LOGGER.debug("successful moelcule addition")
    
    @property
    def periodic_boundaryconditions(self):
        ""
        return self._periodic_boundaryconditions
    
    

    @property
    def forces(self):
        ""
        return self._potentials
    
    @property
    def potentials(self):
        ""
        return self._potentials
    
    @property
    def bead_end_index(self):
        ""
        if len(self.molecules) != 0:
            last_mol_id = sorted(self.molecules.keys())[-1]
            LOGGER.info("last mol ID: %d", last_mol_id)
            lastmolecule = self.molecules[last_mol_id]
            return lastmolecule.bead_index_range["end"]
        else:
            return 0

    
    @property
    def positions(self):
        ""
        positions = {}
        for molecule_id, molecule in self.molecules.items():
            positions.update(molecule.particle_positions)
        return positions
    
    @property
    def ordered_positions(self):
        """Ordered positions using quantities. 

        Returns
        -------
        list
            Simulation particle positions as simtk.unit.Quantity.

        """
        molecule_positions = []
        for molecule_id in sorted(self.molecules.keys()):
            molecule_positions.extend(self.molecules[molecule_id].openmm_chain_positions)
        return [molpos.in_units_of(unit.nanometer) for molpos in molecule_positions]
    
    @property
    def ordered_masses(self):
        """

        Returns
        -------
        list :
            Simulation particle masses as floats in Daltons.

        """
        ordered_masses = []
        for molecule_id in sorted(self.molecules.keys()):
            ordered_masses.extend(self.molecules[molecule_id].ordered_particle_masses)
        return ordered_masses
    
    @property
    def topology(self):
        ""
        topology = app.Topology()
        for molecule_id, molecule in self.molecules.items():
            chain = topology.addChain(molecule._chain_id)
            molecule._add_residues(topology, chain)
            molecule._add_bonds(topology)
        return topology
    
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