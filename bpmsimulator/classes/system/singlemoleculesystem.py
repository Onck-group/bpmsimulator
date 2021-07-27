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
from bpmsimulator.classes.abstract.gromacsapi import GromacsSystemAPI
from bpmsimulator.classes.abstract.openmmapi import OpenmmSystemApi, OpenmmPotentialApi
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
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary
from bpmsimulator.classes.simulation.periodicboundaryconditions import PeriodicBoundaryConditions, SimulationType

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class SingleMoleculeSystem(CoreSystem, GromacsSystemAPI,OpenmmSystemApi):
    """System object"""
    
    
    def __init__(self,molecule, pbc_type="cubic", mdp_files=None):
        """Initialise new system object.

        Returns
        -------
        None.

        """
        self._molecule = molecule
        self._periodic_boundaryconditions = self.calc_periodic_boundary_condition(pbc_type)
        self._openmmsystem = self._create_openmmsystem()
        if mdp_files is None:
            mdp_files = self._default_mdp_files()
        self._mdp_files = mdp_files
    
    def _default_mdp_files(self):
        ""
        if isinstance(self.molecule, ThreeSPNNucleicAcid):
            return threespndata.get_mdp_filenames()
        if isinstance(self.molecule, ThreeBPNNucleicAcid):
            return threebpndata.get_mdp_filenames()
        elif isinstance(self.molecule, OneBPACationPiProtein):
            return onebpadata.get_cationpi_mdp_filenames()
        else:
            return onebpadata.get_mdp_filenames()
    
    def calc_periodic_boundary_condition(self, pbc_type):
        ""
        period_boundary = PeriodicBoundaryConditions(self._calc_periodic_boundary(pbc_type),
                                                     SimulationType.SINGLEMOL)
        return period_boundary
        
    
    def _calc_periodic_boundary(self, pbc_type):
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
    def number_of_molecules(self):
        ""
        return 1
        
    @property
    def molecule_frequency(self):
        ""
        return {self.molecule.name : 1}
        
    @property
    def number_of_beads(self):
        ""
        return len(self.molecule.beads)
    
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
    
    def component_itp_filenames(self):
        ""
        self._protein_file = self.molecule.name +".itp"
        biowriter.write_itp_file(self.molecule, self._protein_file)
        return [self._protein_file]
    
    def bead_itp_filename(self, filename):
        ""
        self._bead_filename = filename
        file_contents = ""
        potentials = self.molecule.potentials
        if "NONBONDED" in potentials.keys():
            file_contents += potentials["NONBONDED"].create_bead_itp_contents()
        # if isinstance(self.molecule, OneBPACationPiProtein):
        #     with open(filename, "w") as bead_file:
        #         bead_file.write(onebpadata.create_cat_pi_forcefieldtable())
        #     return filename
        # elif isinstance(self.molecule, OnebpaProtein):
        #     with open(filename, "w") as bead_file:
        #         bead_file.write(onebpadata.create_nb_forcefieldtable())
        #     return filename
        elif isinstance(self.molecule, ThreeSPNNucleicAcid):
            with open(filename, "w") as bead_file:
                bead_file.write(threespndata.create_nb_forcefieldtable())
            return filename
        # elif isinstance(self.molecule, ThreeBPNNucleicAcid):
        #         threebpndata.create_nb_forcefieldtable()
            
        with open(filename, "w") as bead_file:
                bead_file.write(file_contents)
        return filename
    
    def create_system_pdb_file(self):
        ""
        self._pdb_file = self.molecule.name + ".pdb"
        biowriter.write_pdb_file([self.molecule], self._pdb_file)
        return self._pdb_file
    
    def create_system_ndx_file(self):
        ""
        self._ndx_file = self.molecule.name + ".ndx"
        ndx_dict = self.molecule.to_ndx()
        ndx_dict["SYSTEM"] = [str(bead +1) for bead in self.molecule.beads.keys()]
        biowriter.write_ndx_file(ndx_dict, self._ndx_file)
        return self._ndx_file
    
    def create_top_file(self, **kwargs):
        """Create top file for system, and return top filename.

        Parameters
        ----------
        **kwargs : TYPE
            DESCRIPTION.

        Returns
        -------
        filename : str
            Top filename.

        """
        itp_files = kwargs.get("itpfiles", ["forcefield.itp", self.molecule.name +".itp"])
        top_arguments = {"defaults": gromacsdefaults.TOP_DEFAULTS,
                        "itpfiles": itp_files,
                        "name": self.molecule.name,
                        "molecules": {self.molecule.name:1}}
        top_contents = topcreator.create_top_contents(**top_arguments)
        filename = kwargs.get("top_filename", self.molecule.name +"chain.top")
        with open(filename, "w") as top_file:
            top_file.write(top_contents)
        return filename
    
    def get_filename_data(self, **kwargs):
        ""
        filename_data = {"pdb":self.create_system_pdb_file(),
            "itpfiles":[self.bead_itp_filename(kwargs.pop("beaditp", "forcefield.itp"))] + self.component_itp_filenames(),
            "ndx":self.create_system_ndx_file()}
        filename_data["top"] = self.create_top_file(itpfiles=filename_data["itpfiles"], **kwargs)
        return filename_data
    
    def get_gromacs_simulation_data(self, nonbonded_filename, **kwargs):
        ""
        gromacs_data = {"bonded_potential_files":self.tabulated_bonded_potentials(),
            "nonbonded_potential_file": self.tabulated_nonbonded_potentials(nonbonded_filename,**kwargs),
            "mdp_files": self.mdpfiles}
        if isinstance(self.molecule, ThreeBPNNucleicAcid):
            gromacs_data["pairtable"] = gromacs_data["nonbonded_potential_file"]
        return gromacs_data
        
    @property
    def mdpfiles(self):
        ""
        return self._mdp_files

    def tabulated_bonded_potentials(self):
        ""
        if isinstance(self.molecule, OnebpaProtein):
            return onebpadata.get_bonded_table_filenames()
        elif isinstance(self.molecule, ThreeSPNNucleicAcid):
            return threespndata.get_bonded_potential_filenames()
        elif isinstance(self.molecule, ThreeBPNNucleicAcid):
            return []
        
    def tabulated_nonbonded_potentials(self, filename, **kwargs):
        ""
        potentials = self.molecule.potentials
        if "NONBONDED" in potentials.keys():
            return potentials["NONBONDED"].create_tabulated_nonbonded_potentials(filename, **kwargs)
        # if isinstance(self.molecule, OneBPACationPiProtein):
        #     onebpadata.get_cationpipairpotential_filename(kwargs.get("catpifilename", "nonbondedtable_RK_FYW.xvg"),
        #                                                   ion_conc=kwargs.get("ion_conc", 150),
        #                                                   temperature=kwargs.get("temperature", 300),
        #                                                   rm=kwargs.get("rm", onebpadata.r_catpi))
        #     return onebpadata.get_nonbonded_potential_filename(filename,
        #                                                        ion_conc=kwargs.get("ion_conc", 150),
        #                                                        temperature=kwargs.get("temperature", 300),
        #                                                        sigma=kwargs.get("sigma", 0.6))
        # elif isinstance(self.molecule, OnebpaProtein):
        #     return onebpadata.get_nonbonded_potential_filename(filename,
        #                                                        ion_conc=kwargs.get("ion_conc", 150),
        #                                                        temperature=kwargs.get("temperature", 300),
        #                                                        sigma=kwargs.get("sigma", 0.6))
        elif isinstance(self.molecule, ThreeSPNNucleicAcid):
            # TODO
            return threespndata.get_nonbonded_potential_filename(filename,
                                                                ion_conc=kwargs.get("ion_conc", 150),
                                                                temperature=kwargs.get("temperature", 300),
                                                                sigma=kwargs.get("sigma", 0.6))
        # elif isinstance(self.molecule, ThreeBPNNucleicAcid):
        #     return threebpndata.get_nonbonded_potential_filename(filename,
        #                                                        ion_conc=kwargs.get("ion_conc", 150),
        #                                                        temperature=kwargs.get("temperature", 300),
        #                                                        sigma=kwargs.get("sigma", 0.6))
        

