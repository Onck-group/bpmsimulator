# -*- coding: utf-8 -*-
"""

Class for a single molecule system object.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import openmm as mm
from openmm import unit
from bpmsimulator.classes.abstract.systemcore import CoreSystem
from bpmsimulator.classes.abstract.gromacsapi import GromacsSystemAPI
from bpmsimulator.classes.abstract.openmmapi import OpenmmSystemApi, OpenmmPotentialApi
import bpmsimulator.io.biomoleculewriter as biowriter
from bpmsimulator.information import onebpadata, onebps_data
import bpmsimulator.information.gromacsdefaults as gromacsdefaults
import bpmsimulator.io.topcreator as topcreator
from bpmsimulator.classes.molecule.onebpamultidomainprotein import OneBPAMultiDomainProtein
from bpmsimulator.classes.molecule.threebpnnucleicacid import ThreeBPNNucleicAcid
from bpmsimulator.classes.molecule.onebpsmultidomainpolysaccharide import OnebpsMultiDomainPolySaccharide
from bpmsimulator.classes.molecule.onebpamultidomaincationpiglycoprotein import OneBPAMultiDomainCationPiGlycoProtein
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary
from bpmsimulator.classes.simulation.periodicboundaryconditions import (
    PeriodicBoundaryConditions,
    SimulationType,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)


class SingleMoleculeSystem(CoreSystem, GromacsSystemAPI, OpenmmSystemApi):
    """System object"""

    def __init__(self, molecule, pbc_type="cubic", mdp_files=None, make_openmm_system=False):
        """Initialise new system object.

        Returns
        -------
        None.

        """
        self._molecule = molecule
        self._periodic_boundaryconditions = self.calc_periodic_boundary_condition(
            pbc_type
        )
        if make_openmm_system:
            self._openmmsystem = self._create_openmmsystem()
        else:
            self._openmmsystem = None
        if mdp_files is None:
            mdp_files = self._default_mdp_files()
        self._mdp_files = mdp_files

    def _default_mdp_files(self):
        """"""
        return {}

    def calc_periodic_boundary_condition(self, pbc_type):
        """"""
        period_boundary = PeriodicBoundaryConditions(
            self._calc_periodic_boundary(pbc_type), SimulationType.SINGLEMOL
        )
        return period_boundary

    def _calc_periodic_boundary(self, pbc_type):
        """"""
        if pbc_type == "length":
            return PeriodicBoundary.from_polymer_length(len(self.molecule.monomers))
        elif pbc_type == "cubic":
            return PeriodicBoundary.from_molecule(self.molecule, 50.0)

    @property
    def molecules(self):
        """"""
        return {self.molecule.name: self.molecule}

    @property
    def molecule(self):
        return self._molecule

    @property
    def periodic_boundaryconditions(self):
        """"""
        return self._periodic_boundaryconditions

    @property
    def forces(self):
        """"""
        return list(self.molecules.values())[0].potentials

    @property
    def bead_end_index(self):
        """"""
        return list(self.molecules.values())[0].bead_index_range["end"]

    @property
    def positions(self):
        """"""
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
        """"""
        return 1

    @property
    def molecule_frequency(self):
        """"""
        return {self.molecule.name: 1}

    @property
    def number_of_beads(self):
        """"""
        return len(self.molecule.beads)

    @property
    def topology(self):
        """"""
        return self.molecule.to_topology()

    def _create_openmmsystem(self):
        """"""
        system = mm.System()
        self._update_particles(system)
        self._update_forces(system)
        self._update_periodic_boundary_conditions(system)
        return system

    def _update_particles(self, system):
        """"""
        for bead_mass in self.ordered_masses:
            system.addParticle(bead_mass)

    def _update_forces(self, system):
        """"""
        for force_type, force in self.forces.items():
            if isinstance(force, OpenmmPotentialApi):
                system.addForce(force.openmm_potential)

    def _update_periodic_boundary_conditions(self, system):
        """"""
        system.setDefaultPeriodicBoxVectors(
            self.periodic_boundaryconditions.get_initial_pbcs().x_vector,
            self.periodic_boundaryconditions.get_initial_pbcs().y_vector,
            self.periodic_boundaryconditions.get_initial_pbcs().z_vector,
        )

    @property
    def openmmsystem(self):
        """"""
        return self._openmmsystem

    def component_itp_filenames(self):
        """"""
        self._protein_file = self.molecule.name + ".itp"
        biowriter.write_itp_file(self.molecule, self._protein_file)
        return [self._protein_file]

    def bead_itp_filename(self, filename):
        """"""
        self._bead_filename = filename
        file_contents = ""
        potentials = self.molecule.potentials
        if "NONBONDED" in potentials.keys():
            file_contents += potentials["NONBONDED"].create_bead_itp_contents()

        with open(filename, "w") as bead_file:
            bead_file.write(file_contents)
        return filename




    # This function returns a .pdb and a .cif file for a single-molecule system.
    # Here, we will apply the "Hybrid-36" method to write a PDB. The "hybrid-36" system uses a combination of base-36 (digits 0-9 and letters AZ) instead of just base-10 numbering to avoid running out of unique identifiers
    # (especially in huge molecular systems). In this way, we can handle systems over 100K in size (typical PDB).
    # .cif file --> This file will be written as an additional file, which we will not use in simulation, but will provide information on atom number, etc.

    def create_system_pdb_file(self):
        base = getattr(self.molecule, "name", "singlemolsystem")        # get the name of the molecule from 'self.molecule' via getattr.
        self._pdb_file = base + ".pdb"                                  # For naming - Concatenates the base name with .pdb

        from bpmsimulator.io import biomoleculewriter as biowriter      # Importing biomoleculewriter to write .pdb and .cif.
        # Write .pdb file in hybrid-36 format.
        # self.molecule = molecule to be written, self._pdb_file = name of output PDB file, title = sets the title, model 1 = assigns model number for the PDB file.
        biowriter.write_pdb_file_h36([self.molecule], self._pdb_file, title=base, model=1)

        # also write a CIF for reference
        cif_name = base + ".cif"                                        # For naming - Concatenates the base name with .pdb
        box_lengths = None                                              # Initial Box_length as None.
        try:
            pbcs = self.periodic_boundaryconditions.get_initial_pbcs()  # To retrieve the PBC from the simulation data
            ax = (pbcs.x_vector[0]**2 + pbcs.x_vector[1]**2 + pbcs.x_vector[2]**2)**0.5    # Calculating the length of the box along the x-axis by estimating the magnitude of the x-vector.
            by = (pbcs.y_vector[0]**2 + pbcs.y_vector[1]**2 + pbcs.y_vector[2]**2)**0.5    # Calculating the length of the box along the y-axis by estimating the magnitude of the y-vector.
            cz = (pbcs.z_vector[0]**2 + pbcs.z_vector[1]**2 + pbcs.z_vector[2]**2)**0.5    # Calculating the length of the box along the z-axis by estimating the magnitude of the z-vector.
            box_lengths = (ax, by, cz)      # Update box_lengths
        except Exception:                   # If PBCs are not available, It catches exception.
            pass
        # Write .pdb file in mmCIF format.
        # self.molecule = molecule to be written, cif_name = name of output CIF file, title = sets the title, model 1 = assigns model number for the PDB file, box_length = box lengths pass the mmCIF file.
        biowriter.write_mmcif_file([self.molecule], cif_name, title=base, model=1, box_lengths=box_lengths)

        return self._pdb_file   # Returns the .pdb path  -- Same as before


    def create_system_ndx_file(self):
        """"""
        self._ndx_file = self.molecule.name + ".ndx"
        ndx_dict = self.molecule.to_ndx()
        ndx_dict["SYSTEM"] = [str(bead + 1) for bead in self.molecule.beads.keys()]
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
        itp_files = kwargs.get(
            "itpfiles", ["forcefield.itp", self.molecule.name + ".itp"]
        )
        top_arguments = {
            "defaults": gromacsdefaults.TOP_DEFAULTS,
            "itpfiles": itp_files,
            "name": self.molecule.name,
            "molecules": {self.molecule.name: 1},
        }
        top_contents = topcreator.create_top_contents(**top_arguments)
        filename = kwargs.get("top_filename", self.molecule.name + "chain.top")
        with open(filename, "w") as top_file:
            top_file.write(top_contents)
        return filename

    def get_filename_data(self, **kwargs):
        """"""
        filename_data = {
            "pdb": self.create_system_pdb_file(),
            "itpfiles": [
                self.bead_itp_filename(kwargs.pop("beaditp", "forcefield.itp"))
            ]
            + self.component_itp_filenames(),
            "ndx": self.create_system_ndx_file(),
        }
        filename_data["top"] = self.create_top_file(
            itpfiles=filename_data["itpfiles"], **kwargs
        )
        return filename_data

    def get_gromacs_simulation_data(self, nonbonded_filename, **kwargs):
        """"""
        gromacs_data = {
            "bonded_potential_files": self.tabulated_bonded_potentials(),
            "nonbonded_potential_file": self.tabulated_nonbonded_potentials(
                nonbonded_filename, **kwargs
            ),
            "mdp_files": self.mdpfiles,
        }
        if isinstance(self.molecule, ThreeBPNNucleicAcid):
            gromacs_data["pairtable"] = gromacs_data["nonbonded_potential_file"]
        return gromacs_data

    @property
    def mdpfiles(self):
        """"""
        return self._mdp_files

    def tabulated_bonded_potentials(self):
        """"""
        if isinstance(self.molecule, OneBPAMultiDomainCationPiGlycoProtein):
            return [*onebpadata.get_bonded_table_filenames(), *onebps_data.get_bonded_table_filenames()]
        elif isinstance(self.molecule, OneBPAMultiDomainProtein):
            return onebpadata.get_bonded_table_filenames()
        elif isinstance(self.molecule, ThreeBPNNucleicAcid):
            return []
        elif isinstance(self.molecule, OnebpsMultiDomainPolySaccharide):
            return onebps_data.get_bonded_table_filenames()

    def tabulated_nonbonded_potentials(self, filename, **kwargs):
        """"""
        potentials = self.molecule.potentials
        if "NONBONDED" in potentials.keys():
            return potentials["NONBONDED"].create_tabulated_nonbonded_potentials(
                filename, **kwargs
            )
