# -*- coding: utf-8 -*-
"""

Class for a multi molecule system object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import openmm as mm
from openmm import app
from openmm import unit
from bpmsimulator.classes.abstract.systemcore import CoreSystem
from bpmsimulator.classes.abstract.extendedsystem import ExtendedSystem
from bpmsimulator.classes.abstract.gromacsapi import GromacsSystemAPI
from bpmsimulator.classes.abstract.openmmapi import OpenmmSystemApi, OpenmmPotentialApi
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary
import bpmsimulator.io.biomoleculewriter as biowriter
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.information.threespndata as threespndata
import bpmsimulator.information.threebpndata as threebpndata
import bpmsimulator.information.gromacsdefaults as gromacsdefaults
import bpmsimulator.io.topcreator as topcreator
from bpmsimulator.classes.molecule.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.molecule.onebpacationpiprotein import OneBPACationPiProtein
from bpmsimulator.classes.molecule.threespnnucleicacid import ThreeSPNNucleicAcid
from bpmsimulator.classes.molecule.threebpnnucleicacid import ThreeBPNNucleicAcid
from bpmsimulator.classes.simulation.periodicboundaryconditions import PeriodicBoundaryConditions, SimulationType

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class MultiMoleculeSystem(CoreSystem,ExtendedSystem, GromacsSystemAPI, OpenmmSystemApi):
    """System object"""
    
    @classmethod
    def from_box_length(cls, potentials=None,molecules=None,box_length=None,
                        mdp_files=None,sim_type=SimulationType.DROPLET):
        ""
        sim_type = cls._determine_sim_type(sim_type)
        periodic_boundarycondition = cls._calc_periodic_boundary_box_length(box_length)
        return MultiMoleculeSystem(potentials=potentials, molecules=molecules,
                                   initial_pbc=periodic_boundarycondition,
                                   mdp_files=mdp_files,
                                   sim_type=sim_type)
    
    @classmethod
    def from_initial_boundaries(cls, potentials=None,molecules=None,box_lengths=None,
                        mdp_files=None,sim_type=SimulationType.SLAB):
        ""
        sim_type = cls._determine_sim_type(sim_type)
        periodic_boundarycondition = cls._calc_periodic_boundary_box_lengths(box_lengths)
        return MultiMoleculeSystem(potentials=potentials, molecules=molecules,
                                   initial_pbc=periodic_boundarycondition,
                                   mdp_files=mdp_files,
                                   sim_type=sim_type)
    
    def __init__(self,potentials=None, molecules=None,initial_pbc=None, mdp_files=None,
                 sim_type=SimulationType.DROPLET):
        """Initialise new system object.

        Returns
        -------
        None.

        """
        self._potentials = potentials
        self._molecules = {}
        self.add_molecules(molecules)
        
        self._periodic_boundaryconditions = self._calc_periodic_boundary_condition(initial_pbc,
                                                                                   sim_type)
        self._openmmsystem = self._create_openmmsystem()
        
        if mdp_files is None:
            mdp_files = self._default_mdp_files()
        self._mdp_files = mdp_files
    
    
    
    @classmethod
    def _determine_sim_type(cls, sim_type):
        ""
        if isinstance(sim_type, SimulationType):
            return sim_type
        elif isinstance(sim_type, str):
            return SimulationType[sim_type.upper()]
    
    def _default_mdp_files(self):
        ""
        return {}
    
    
    def _calc_periodic_boundary_condition(self, period_boundary, sim_type):
        ""
        if period_boundary is None:
            period_boundary = PeriodicBoundary.from_bead_positions(self.ordered_positions, 50.0)
    
        periodic_boundary = PeriodicBoundaryConditions(period_boundary,
                                                     sim_type)
        return periodic_boundary
        
    @classmethod
    def _calc_periodic_boundary_box_length(cls, box_length):
        ""
        if box_length is not None:
            return PeriodicBoundary.from_specified_distance(box_length)
        else:
            return None
    
    @classmethod
    def _calc_periodic_boundary_box_lengths(cls, box_lengths):
        ""
        if box_lengths is not None:
            return PeriodicBoundary.from_specified_distances(box_lengths[0],
                                                             box_lengths[1],
                                                             box_lengths[2])
        else:
            return None
    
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
            molecule = molecule.create_copy(bead_id_start=id_start, potentials=self.potentials)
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
            LOGGER.debug("successful molecule addition")
    
    @property
    def periodic_boundaryconditions(self):
        ""
        return self._periodic_boundaryconditions
    
    def get_secondary_pbc(self,**kwargs):
        ""
        return self.periodic_boundaryconditions.get_secondary_pbcs(**kwargs)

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
    def number_of_molecules(self):
        ""
        return len(self.molecules)
        
    @property
    def molecule_frequency(self):
        ""
        mol_frequencies = {}
        for molecule_id, molecule in self.molecules.items():
            if molecule.name in mol_frequencies.keys():
                mol_frequencies[molecule.name] += 1
            else:
                mol_frequencies[molecule.name] = 1
        return  mol_frequencies
        
    @property
    def number_of_beads(self):
        ""
        return len(self.ordered_positions)
    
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
            if isinstance(force, OpenmmPotentialApi):
                system.addForce(force.openmm_potential)
    
    def _update_periodic_boundary_conditions(self, system):
        ""
        system.setDefaultPeriodicBoxVectors(self.periodic_boundaryconditions.get_initial_pbcs().x_vector,
                                            self.periodic_boundaryconditions.get_initial_pbcs().y_vector,
                                            self.periodic_boundaryconditions.get_initial_pbcs().z_vector)
    
    @property
    def openmmsystem(self):
        ""
        return self._openmmsystem
    
    
    def _molecule_types(self):
        ""
        mol_types = [type(molecule) for molecule in self.molecules.values()]
        return set(mol_types)
        
    
    def create_top_file(self, **kwargs):
        ""
        itp_files = kwargs.get("itpfiles", ["forcefield.itp", ])
        top_arguments = {"defaults": gromacsdefaults.TOP_DEFAULTS,
                        "itpfiles": itp_files,
                        "name": kwargs.get("systemname", "Multimolecule"),
                        "molecules": kwargs.get("mol_frequencies", {})}
        top_contents = topcreator.create_top_contents(**top_arguments)
        filename = kwargs.get("top_filename", "multimolsystem.top")
        with open(filename, "w") as top_file:
            top_file.write(top_contents)
        return filename
    
    
    def create_system_pdb_file(self, **kwargs):
        ""
        self._pdb_file = kwargs.get("pdb_filename", "multimolsystem.pdb")
        biowriter.write_pdb_file(self.molecules.values(), self._pdb_file)
        return self._pdb_file
    
    def create_system_ndx_file(self, **kwargs):
        ""
        self._ndx_file = kwargs.get("ndxname", "system.ndx")
        ndx_dict = {}
        system_indices = []
        for mol_id, molecule in self.molecules.items():
            mol_ndx = molecule.to_ndx(chain_name="{}_{}".format(molecule.name, str(mol_id)),**kwargs)
            for group_name, indices in mol_ndx.items():
                if group_name in ndx_dict.keys():
                    ndx_dict[group_name].extend(indices)
                else:
                    ndx_dict[group_name] = indices
            system_indices.extend([str(bead +1) for bead in molecule.beads.keys()])
        ndx_dict["SYSTEM"] = system_indices
        biowriter.write_ndx_file(ndx_dict, self._ndx_file)
        return self._ndx_file
    
    def component_itp_filenames(self):
        ""
        component_filenames = []
        component_frequency = {}
        for molecule_id in self.molecules.keys():
            molecule = self.molecules[molecule_id]
            if molecule.name in component_frequency.keys():
                component_frequency[molecule.name] = component_frequency[molecule.name]+1
            else:
                comp_filename = molecule.name +".itp"
                biowriter.write_itp_file(molecule, comp_filename)
                component_filenames.append(comp_filename)
                component_frequency[molecule.name] = 1
        return component_filenames, component_frequency
    
    
    def bead_itp_filename(self, filename):
        ""
        molecule_types = self._molecule_types()
        self._bead_filename = filename
        file_contents = ""
        potentials = self.potentials
        if "NONBONDED" in potentials.keys():
            file_contents += potentials["NONBONDED"].create_bead_itp_contents()
        # if OneBPACationPiProtein in molecule_types:
        #     file_contents += onebpadata.create_cat_pi_forcefieldtable()
        # elif OnebpaProtein in molecule_types:
        #     # This is to avoid duplicate entries if 1BPA and 1BPAcation pi moelcules are both present.
        #     file_contents += onebpadata.create_nb_forcefieldtable()
        # if ThreeSPNNucleicAcid in molecule_types:
        #     file_contents += threespndata.create_nb_forcefieldtable()
        # if ThreeBPNNucleicAcid in molecule_types:
        #     file_contents += threebpndata.create_nb_forcefieldtable()

        with open(filename, "w") as bead_file:
                bead_file.write(file_contents)
        return filename
        
    @property
    def mdpfiles(self):
        ""
        return self._mdp_files
    
    def tabulated_bonded_potentials(self, **kwargs):
        ""
        molecule_types = self._molecule_types()
        bonded_tables = []
        
        if OnebpaProtein or OneBPACationPiProtein in molecule_types:
            bonded_tables.extend(onebpadata.get_bonded_table_filenames())
        if ThreeSPNNucleicAcid in molecule_types:
            bonded_tables.extend(threespndata.get_bonded_potential_filenames())
        
        return bonded_tables
    
    def tabulated_nonbonded_potentials(self, filename, **kwargs):
        ""
        molecule_types = self._molecule_types()
        potentials = self.potentials
        if "NONBONDED" in potentials.keys():
            return potentials["NONBONDED"].create_tabulated_nonbonded_potentials(filename, **kwargs)
        # if len(molecule_types) == 1 and  OneBPACationPiProtein in molecule_types:
        #     onebpadata.get_cationpipairpotential_filename(kwargs.get("catpifilename", "nonbondedtable_RK_FYW.xvg"),
        #                                                   ion_conc=kwargs.get("ion_conc", 150),
        #                                                   temperature=kwargs.get("temperature", 300),
        #                                                   rm=kwargs.get("rm", onebpadata.r_catpi))
        #     return onebpadata.get_nonbonded_potential_filename(filename,
        #                                                        ion_conc=kwargs.get("ion_conc", 150),
        #                                                        temperature=kwargs.get("temperature", 300),
        #                                                        sigma=kwargs.get("sigma", 0.6))
        # elif len(molecule_types) == 1 and  OnebpaProtein in molecule_types:
        #     return onebpadata.get_nonbonded_potential_filename(filename,
        #                                                        ion_conc=kwargs.get("ion_conc", 150),
        #                                                        temperature=kwargs.get("temperature", 300),
        #                                                        sigma=kwargs.get("sigma", 0.6))
        # elif len(molecule_types) == 1 and ThreeSPNNucleicAcid in molecule_types:
        #     # TODO
        #     return threespndata.get_nonbonded_potential_filename(filename,
        #                                                        ion_conc=kwargs.get("ion_conc", 150),
        #                                                        temperature=kwargs.get("temperature", 300),
        #                                                        sigma=kwargs.get("sigma", 0.6))
        # elif len(molecule_types) == 1 and ThreeBPNNucleicAcid in molecule_types:
        #     return threebpndata.get_nonbonded_potential_filename(filename,
        #                                                        ion_conc=kwargs.get("ion_conc", 150),
        #                                                        temperature=kwargs.get("temperature", 300),
        #                                                        sigma=kwargs.get("sigma", 0.6))
    
    
    def get_filename_data(self, **kwargs):
        ""
        mol_itp_files, mol_frequencies = self.component_itp_filenames()
        filename_data = {"pdb":self.create_system_pdb_file(),
            "itpfiles":[self.bead_itp_filename(kwargs.pop("beaditp", "forcefield.itp"))] + mol_itp_files,
            "ndx":self.create_system_ndx_file(**kwargs)}
        filename_data["top"] = self.create_top_file(itpfiles=filename_data["itpfiles"],
                                                    mol_frequencies=mol_frequencies,
                                                    **kwargs)
        return filename_data
        
    
    def get_gromacs_simulation_data(self, nonbonded_filename, **kwargs):
        ""
        gromacs_data = {"bonded_potential_files":self.tabulated_bonded_potentials(),
            "nonbonded_potential_file": self.tabulated_nonbonded_potentials(nonbonded_filename,**kwargs),
            "mdp_files": self.mdpfiles}
        if ThreeBPNNucleicAcid in self._molecule_types():
            gromacs_data["pairstable"] = gromacs_data["nonbonded_potential_file"]
        return gromacs_data