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
from bpmsimulator.information import onebpadata, onebps_data
import bpmsimulator.information.gromacsdefaults as gromacsdefaults
import bpmsimulator.io.topcreator as topcreator
from bpmsimulator.classes.molecule.onebpamultidomainprotein import OneBPAMultiDomainProtein
from bpmsimulator.classes.molecule.onebpamultidomaincationpiprotein import OneBPAMultiDomainCationPiProtein
from bpmsimulator.classes.molecule.onebpsmultidomainpolysaccharide import OnebpsMultiDomainPolySaccharide
from bpmsimulator.classes.molecule.onebpamultidomaincationpiglycoprotein import OneBPAMultiDomainCationPiGlycoProtein
from bpmsimulator.classes.molecule.foldedthreebpnnucleicacid import (
    FoldedThreeBPNNucleicAcid,
)
from bpmsimulator.classes.molecule.threebpnnucleicacid import ThreeBPNNucleicAcid
from bpmsimulator.classes.simulation.periodicboundaryconditions import (
    PeriodicBoundaryConditions,
    SimulationType,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


class MultiMoleculeSystem(
    CoreSystem, ExtendedSystem, GromacsSystemAPI, OpenmmSystemApi
):
    """System object"""

    @classmethod
    def from_box_length(
        cls,
        potentials=None,
        molecules=None,
        box_length=None,
        mdp_files=None,
        sim_type=SimulationType.DROPLET,
        make_openmm_system=False,
    ):
        """"""
        sim_type = cls._determine_sim_type(sim_type)
        periodic_boundarycondition = cls._calc_periodic_boundary_box_length(box_length)
        return MultiMoleculeSystem(
            potentials=potentials,
            molecules=molecules,
            initial_pbc=periodic_boundarycondition,
            mdp_files=mdp_files,
            sim_type=sim_type,
            make_openmm_system=make_openmm_system,
        )

    @classmethod
    def from_initial_boundaries(
        cls,
        potentials=None,
        molecules=None,
        box_lengths=None,
        mdp_files=None,
        sim_type=SimulationType.SLAB,
        make_openmm_system=False,
    ):
        """"""
        sim_type = cls._determine_sim_type(sim_type)
        periodic_boundarycondition = cls._calc_periodic_boundary_box_lengths(
            box_lengths
        )
        return MultiMoleculeSystem(
            potentials=potentials,
            molecules=molecules,
            initial_pbc=periodic_boundarycondition,
            mdp_files=mdp_files,
            sim_type=sim_type,
            make_openmm_system=make_openmm_system,
        )

    def __init__(
        self,
        potentials=None,
        molecules=None,
        initial_pbc=None,
        mdp_files=None,
        sim_type=SimulationType.DROPLET,
        make_openmm_system=False,
    ):
        """Initialise new system object.

        Returns
        -------
        None.

        """
        self._potentials = potentials
        self._molecules = {}
        self.add_molecules(molecules)

        self._periodic_boundaryconditions = self._calc_periodic_boundary_condition(
            initial_pbc, sim_type
        )
        if make_openmm_system:
            self._openmmsystem = self._create_openmmsystem()
        else:
            self._openmmsystem = None

        if mdp_files is None:
            mdp_files = self._default_mdp_files()
        self._mdp_files = mdp_files

    @classmethod
    def _determine_sim_type(cls, sim_type):
        """"""
        if isinstance(sim_type, SimulationType):
            return sim_type
        elif isinstance(sim_type, str):
            return SimulationType[sim_type.upper()]

    def _default_mdp_files(self):
        """"""
        return {}

    def _calc_periodic_boundary_condition(self, period_boundary, sim_type):
        """"""
        if period_boundary is None:
            period_boundary = PeriodicBoundary.from_bead_positions(
                self.ordered_positions, 50.0
            )

        periodic_boundary = PeriodicBoundaryConditions(period_boundary, sim_type)
        return periodic_boundary

    @classmethod
    def _calc_periodic_boundary_box_length(cls, box_length):
        """"""
        if box_length is not None:
            return PeriodicBoundary.from_specified_distance(box_length)

    @classmethod
    def _calc_periodic_boundary_box_lengths(cls, box_lengths):
        """"""
        if box_lengths is not None:
            return PeriodicBoundary.from_specified_distances(
                box_lengths[0], box_lengths[1], box_lengths[2]
            )

    @property
    def molecules(self):
        """"""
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
        id_start = self.bead_end_index + 1 if self.bead_end_index != 0 else 0
        if molecule.molecule_id not in self.molecules.keys():
            molecule = molecule.create_copy(
                bead_id_start=id_start, potentials=self.potentials
            )
            self._molecules.update({molecule.molecule_id: molecule})

        elif overwrite:
            molecule = molecule.create_copy(
                id_start=id_start, potentials=self.potentials
            )
            self._molecules.update({molecule.molecule_id: molecule})
        else:
            raise ValueError("Molecule with this ID alreaedy exists in this system.")

    def add_molecules(self, molecules):
        """"""
        for molecule in molecules:
            self.add_molecule(molecule)
            LOGGER.debug("successful molecule addition")

    @property
    def periodic_boundaryconditions(self):
        """"""
        return self._periodic_boundaryconditions

    def get_secondary_pbc(self, **kwargs):
        """"""
        return self.periodic_boundaryconditions.get_secondary_pbcs(**kwargs)

    @property
    def forces(self):
        """"""
        return self._potentials

    @property
    def potentials(self):
        """"""
        return self._potentials

    @property
    def bead_end_index(self):
        """"""
        if len(self.molecules) != 0:
            last_mol_id = sorted(self.molecules.keys())[-1]
            LOGGER.info("last mol ID: %d", last_mol_id)
            lastmolecule = self.molecules[last_mol_id]
            return lastmolecule.bead_index_range["end"]
        else:
            return 0

    @property
    def positions(self):
        """"""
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
            molecule_positions.extend(
                self.molecules[molecule_id].openmm_chain_positions
            )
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
        """"""
        return len(self.molecules)

    @property
    def molecule_frequency(self):
        """"""
        mol_frequencies = {}
        for molecule_id, molecule in self.molecules.items():
            if molecule.name in mol_frequencies.keys():
                mol_frequencies[molecule.name] += 1
            else:
                mol_frequencies[molecule.name] = 1
        return mol_frequencies

    @property
    def number_of_beads(self):
        """"""
        return len(self.ordered_positions)

    @property
    def topology(self):
        """"""
        topology = app.Topology()
        for molecule_id, molecule in self.molecules.items():
            chain = topology.addChain(molecule._chain_id)
            molecule._add_residues(topology, chain)
            molecule._add_bonds(topology)
        return topology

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

    def _molecule_types(self):
        """"""
        mol_types = [type(molecule) for molecule in self.molecules.values()]
        return set(mol_types)

    def create_top_file(self, **kwargs):
        """"""
        itp_files = kwargs.get(
            "itpfiles",
            [
                "forcefield.itp",
            ],
        )
        top_arguments = {
            "defaults": gromacsdefaults.TOP_DEFAULTS,
            "itpfiles": itp_files,
            "name": kwargs.get("systemname", "Multimolecule"),
            "molecules": kwargs.get("mol_frequencies", {}),
        }
        top_contents = topcreator.create_top_contents(**top_arguments)
        filename = kwargs.get("top_filename", "multimolsystem.top")
        with open(filename, "w") as top_file:
            top_file.write(top_contents)
        return filename



    # This function returns a .pdb and a .cif file for a multimolecule system.
    # Here, we apply the "Hybrid-36" method to write a PDB. The "hybrid-36" system uses a combination of base-36 (digits 0-9 and letters AZ) instead of just base-10 numbering to avoid running out of unique identifieres
    # (especially in huge molecular systems). In this way, we can handle systems over 100K in size (typical PDB). 
    # cif file --> This file will be written as an additional file, which we will not use in simulation, but will provide information on atom number, etc.
    def create_system_pdb_file(self, **kwargs):
        self._pdb_file = kwargs.get("pdb_filename", "multimolsystem.pdb")  # Same as before - Seeting .pdb filename.

        from bpmsimulator.io import biomoleculewriter as biowriter         # Importing biomoleculewriter to write .pdb and .cif.
        mols = list(self.molecules.values())                               # converts the values ​​from self. molecules into a list - Easier to handle them

        # Write .pdb file in hybrid-36 format.
        # mols = list of molecules to be written, self._pdb_file = name of output PDB file, title = sets the title, model 1 = assigns model number for the PDB file.
        biowriter.write_pdb_file_h36(
            mols, self._pdb_file, title="MULTIMOLECULE", model=1
        )

        # Creates .cif file
        cif_name = self._pdb_file[:-4] + ".cif"             # Changes the last 4 characters. (from .pdb to .cif)
        box_lengths = None                                  # Initial Box_length as None.
        try:
            pbcs = self.periodic_boundaryconditions.get_initial_pbcs()                      # To retrieve the PBC from the simulation data
            ax = (pbcs.x_vector[0]**2 + pbcs.x_vector[1]**2 + pbcs.x_vector[2]**2)**0.5     # Calculating the length of the box along the x-axis by estimating the magnitude of the x-vector.
            by = (pbcs.y_vector[0]**2 + pbcs.y_vector[1]**2 + pbcs.y_vector[2]**2)**0.5     # Calculating the length of the box along the y-axis by estimating the magnitude of the y-vector.
            cz = (pbcs.z_vector[0]**2 + pbcs.z_vector[1]**2 + pbcs.z_vector[2]**2)**0.5     # Calculating the length of the box along the z-axis by estimating the magnitude of the z-vector.
            box_lengths = (ax, by, cz)      # Update box_lengths
        except Exception:                   # If PBCs are not available, It catches exception.
            pass

        # Write .pdb file in mmCIF format.
        # mols = list of molecules to be written, cif_name = name of output CIF file, title = sets the title, model 1 = assigns model number for the PDB file, box_length = box lengths pass the mmCIF file.
        biowriter.write_mmcif_file(
            mols, cif_name, title="MULTIMOLECULE", model=1, box_lengths=box_lengths
        )

        return self._pdb_file  # Returns the .pdb path  -- Same as before


    def create_system_ndx_file(self, **kwargs):
        """"""
        self._ndx_file = kwargs.get("ndxname", "system.ndx")
        ndx_dict = {}
        system_indices = []
        for mol_id, molecule in self.molecules.items():
            mol_ndx = molecule.to_ndx(
                chain_name="{}_{}".format(molecule.name, str(mol_id)), **kwargs
            )
            for group_name, indices in mol_ndx.items():
                if group_name in ndx_dict.keys():
                    ndx_dict[group_name].extend(indices)
                else:
                    ndx_dict[group_name] = indices
            system_indices.extend([str(bead + 1) for bead in molecule.beads.keys()])
        ndx_dict["SYSTEM"] = system_indices
        biowriter.write_ndx_file(ndx_dict, self._ndx_file)
        return self._ndx_file

    def component_itp_filenames(self):
        """"""
        component_filenames = []
        component_frequency = {}
        for molecule_id in self.molecules.keys():
            molecule = self.molecules[molecule_id]
            if molecule.name in component_frequency.keys():
                component_frequency[molecule.name] = (
                    component_frequency[molecule.name] + 1
                )
            else:
                comp_filename = molecule.name + ".itp"
                biowriter.write_itp_file(molecule, comp_filename)
                component_filenames.append(comp_filename)
                component_frequency[molecule.name] = 1
        return component_filenames, component_frequency

    def bead_itp_filename(self, filename):
        """"""
        self._bead_filename = filename
        file_contents = ""
        potentials = self.potentials
        if "NONBONDED" in potentials.keys():
            file_contents += potentials["NONBONDED"].create_bead_itp_contents()

        LOGGER.debug(f"Bead itp contents:\n{file_contents}")
        with open(filename, "w") as bead_file:
            bead_file.write(file_contents)
        return filename

    @property
    def mdpfiles(self):
        """"""
        return self._mdp_files

    def tabulated_bonded_potentials(self, **kwargs):
        """"""
        molecule_types = self._molecule_types()
        bonded_tables = []
        LOGGER.debug(f"Molecule type: {molecule_types}")
        if any([mol_type in [OneBPAMultiDomainProtein, OneBPAMultiDomainCationPiProtein, OneBPAMultiDomainCationPiGlycoProtein] for mol_type in molecule_types]):
            bonded_tables.extend(onebpadata.get_bonded_table_filenames())
        if any([mol_type in [OneBPAMultiDomainCationPiGlycoProtein, OnebpsMultiDomainPolySaccharide] for mol_type in molecule_types]):
            bonded_tables.extend(onebps_data.get_bonded_table_filenames())
        return bonded_tables

    def tabulated_nonbonded_potentials(self, filename, **kwargs):
        """"""
        potentials = self.potentials
        if "NONBONDED" in potentials.keys():
            return potentials["NONBONDED"].create_tabulated_nonbonded_potentials(
                filename, **kwargs
            )

    def get_filename_data(self, **kwargs):
        """"""
        mol_itp_files, mol_frequencies = self.component_itp_filenames()
        filename_data = {
            "pdb": self.create_system_pdb_file(),
            "itpfiles": [
                self.bead_itp_filename(kwargs.pop("beaditp", "forcefield.itp"))
            ]
            + mol_itp_files,
            "ndx": self.create_system_ndx_file(**kwargs),
        }
        filename_data["top"] = self.create_top_file(
            itpfiles=filename_data["itpfiles"],
            mol_frequencies=mol_frequencies,
            **kwargs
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
        if (
            ThreeBPNNucleicAcid in self._molecule_types()
            or FoldedThreeBPNNucleicAcid in self._molecule_types()
        ):
            gromacs_data["pairstable"] = gromacs_data["nonbonded_potential_file"]
        return gromacs_data
