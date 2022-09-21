# -*- coding: utf-8 -*-
"""
Polysaccharide class.

:Authors:
    Saber shakibi <sbr-shakibi>
"""


import logging
import copy
import numpy as np
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.abstract.polymer import Polymer
from bpmsimulator.classes.abstract.protein import Protein
from bpmsimulator.classes.abstract.molecule import Molecule
from bpmsimulator.classes.abstract.beadgroup import BeadGroup
import bpmsimulator.classes.abstract.gromacsapi as gromacsapi
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.bead.virtualsite import VirtualSite
from bpmsimulator.classes.bond.bond import Bond
from bpmsimulator.generators.bondmapgenerator import generate_onebpa_protein_bondmap
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential)
from bpmsimulator.classes.potential.onebps.onebps_angle_potential import (
    OneBPSAnglePotential)
from bpmsimulator.classes.potential.onebps.onebps_dihedral_potential import ( 
    OneBPSDihedralPotential)
from bpmsimulator.classes.potential.onebps.onebps_bonded_potential import (
    OneBPSBondedPotential)
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import (
    OnebpaNonbondedPotential)
from bpmsimulator.information import onebps_data
import pdb

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS_FOR_GROM_1BPS = {"BONDING":OneBPSBondedPotential(),
                                    "ANGULAR":OneBPSAnglePotential(),
                                    "DIHEDRAL":OneBPSDihedralPotential(),
                                    "NONBONDED":OnebpaNonbondedPotential(ion_concentration=150,temperature=300)
                                    }


class Onebps_polysacch(
    Molecule,
    BeadGroup,
    Polymer,
    Protein,
    gromacsapi.GromacsMoleculeApi,
    gromacsapi.GromacsPotentialApi,
):
    """Polysaccharide class"""

    def __init__(
        self,
        name,
        monomers=None,
        bondmap=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_1BPS),
        chain_id=None,
        molecule_id=None,
        update_potential_values=True,
    ):
        """"""
        self._name = name
        self._monomers = monomers
        self._bondmap = bondmap
        self._potentials = potentials
        if chain_id is None:
            chain_id = 0
        self._chain_id = chain_id
        if molecule_id is None:
            molecule_id = 0
        self._molecule_id = molecule_id

    def __repr__(self):
        """"""
        return f"""Onebps_polysacch({self.name}, monomers={self.monomers}, bondmap={self.bondmap},
                 potentials=self.potentials,
                 chain_id={self._chain_id}, molecule_id={self.molecule_id})"""

    def __eq__(self, other):
        """"""
        if not isinstance(other, Onebps_polysacch):
            return False

        if (
            self.name == other.name
            and self.bondmap == other.bondmap
            and self.monomers == other.monomers
        ):
            return all(
                self.potentials[pot].serialize() == other.potentials[pot].serialize()
                for pot in self.potentials.keys()
            )
        else:
            return False

    def has_same_topology(self, other):
        """"""
        if not isinstance(other, Onebps_polysacch):
            return False

        if self.name == other.name and len(self.beads) == len(other.beads):
            return self._has_same_bead_sequence(other)
        else:
            return False

    def _has_same_bead_sequence(self, other):
        """"""
        for i in range(len(self.beads)):
            if (
                self.beads[self.bead_index_range["start"] + i].name
                != other.beads[other.bead_index_range["start"] + i].name
            ):
                return False
        return True

    @property
    def molecule_id(self):
        """"""
        return self._molecule_id

    @property
    def name(self):
        """"""
        return self._name

    @property
    def monomers(self):
        """"""
        return self._monomers

    @property
    def beads(self):
        """"""
        beads = {}
        for monomer in self.monomers.values():
            beads.update({bead.id: bead for bead in monomer.beads})
        return beads

    @property
    def vsites(self):
        """List of virtual sites in the molecule"""
        vsite_list={}
        for bead_index in self.beads:
            bead= self.beads[bead_index]
            if isinstance(bead, VirtualSite):
                vsite_list.update({bead.id: bead})
        return vsite_list

    @property
    def bead_index_range(self):
        """"""
        first_bead_id = min(self.beads.keys())
        last_bead_id = max(self.beads.keys())
        return {"start": first_bead_id, "end": last_bead_id}

    def residues(self):
        """"""
        return self.monomers

    @property
    def particle_positions(self):
        """"""
        positions = {}
        for monomer in self.monomers.values():
            positions.update(monomer.positions)
        return positions

    @property
    def ordered_particle_positions(self):
        """"""
        ordered_positions = []
        for monomer_id in sorted(self.monomers.keys()):
            ordered_positions.extend(self.monomers[monomer_id].ordered_positions)
        return ordered_positions

    @property
    def particle_masses(self):
        """"""
        masses = {}
        for monomer in self.monomers.values():
            masses.update(monomer.masses)
        return masses

    @property
    def ordered_particle_masses(self):
        """"""
        ordered_masses = []
        for monomer_id in sorted(self.monomers.keys()):
            ordered_masses.extend(self.monomers[monomer_id].ordered_masses)
        return ordered_masses

    @property
    def bondmap(self):
        """"""
        return self._bondmap

    @property
    def potentials(self):
        """"""
        return self._potentials

    @property
    def bonding_pairs(self):
        """"""
        return self.bondmap.bonding_pairs

    @property
    def angular_trios(self):
        """"""
        return self.bondmap.angular_trios

    @property
    def dihedral_quartets(self):
        """"""
        return self.bondmap.dihedral_quartets

    @property

    def _add_residues(self, topology, chain):
        """"""
        for monomer_index, monomer in self.monomers.items():
            residue = self._make_residue(monomer, topology, chain)

    def _make_residue(self, monomer, topology, chain):
        """"""
        residue = topology.addResidue(monomer.residue, chain, id=monomer.monomer_id)
        for bead in monomer.beads:
            self._make_atom(bead, residue, topology)


    def _add_bonds(self, topology):
        """"""
        for bond in self.bonding_pairs:
            self._make_bond(topology, *bond)

    def _make_bond(self, topology, particle1, particle2):
        """"""
        topology.addBond(particle1, particle2)

    def disulphide_links(self):
        """"""
        raise ValueError("Not implemented in 1BPA model")

    @property
    def openmm_topology_chain(self):
        """"""
        return self._topology, self._chain

    def update_potentials(self):
        """"""
        LOGGER.info("updating bonding potential")
        if (
            "BONDING" in self.potentials.keys()
            or "1BPSBONDING" in self.potentials.keys()
        ):
            self._update_bond_potential()
        if (
            "ANGULAR" in self.potentials.keys()
            or "1BPSANGULAR" in self.potentials.keys()
        ):
            self._update_angle_potential()
        if (
            "DIHEDRAL" in self.potentials.keys()
            or "1BPSDIHEDRAL" in self.potentials.keys()
        ):
            self._update_dihedral_potential()
        if (
            "NONBONDED" in self.potentials.keys()
            or "1BPSNONBONDED" in self.potentials.keys()
        ):
            self._update_nonbonded_potential()
        else:
            if (
                "COULOMB" in self.potentials.keys()
                or "1BPSCOULOMB" in self.potentials.keys()
            ):
                self._update_coulomb_potential()
            if (
                "DISPERSION" in self.potentials.keys()
                or "1BPSDISPERSION" in self.potentials.keys()
            ):
                self._update_dispersion_potential()

        LOGGER.info("updating exclusions")
        self._update_exclusions()

    def _update_angle_potential(self):
        """"""
        beads_by_id = self.beads
        potential = (
            self.potentials["ANGULAR"]
            if "ANGULAR" in self.potentials.keys()
            else self.potentials["1BPSANGULAR"]
        )
        for angle_trio in self.angular_trios:
            potential.add_force(
                beads_by_id[angle_trio[0]],
                beads_by_id[angle_trio[1]],
                beads_by_id[angle_trio[2]],
            )

    def _update_bond_potential(self):
        """"""
        beads_by_id = self.beads
        bonding_potential = (
            self.potentials["BONDING"]
            if "BONDING" in self.potentials.keys()
            else self.potentials["1BPSBONDING"]
        )
        for bonding_pair in self.bonding_pairs:
            bonding_potential.add_force(
                beads_by_id[bonding_pair[0]], beads_by_id[bonding_pair[1]]
            )

    def _update_dihedral_potential(self):
        """"""
        beads_by_id = self.beads
        dihedral_potential = (
            self.potentials["DIHEDRAL"]
            if "DIHEDRAL" in self.potentials.keys()
            else self.potentials["1BPSDIHEDRAL"]
        )
        for dihedral_quartet in self.dihedral_quartets:
            dihedral_potential.add_force(
                beads_by_id[dihedral_quartet[0]],
                beads_by_id[dihedral_quartet[1]],
                beads_by_id[dihedral_quartet[2]],
                beads_by_id[dihedral_quartet[3]],
            )

    def _update_nonbonded_potential(self):
        """"""
        beads_by_id = self.beads
        potential = (
            self.potentials["NONBONDED"]
            if "NONBONDED" in self.potentials.keys()
            else self.potentials["1BPSNONBONDED"]
        )

    def _update_coulomb_potential(self):
        """"""
        beads_by_id = self.beads
        potential = (
            self.potentials["COULOMB"]
            if "COULOMB" in self.potentials.keys()
            else self.potentials["1BPSCOULOMB"]
        )
        for bead_id in sorted(beads_by_id.keys()):
            potential.add_force(beads_by_id[bead_id])

    def _update_dispersion_potential(self):
        """"""
        beads_by_id = self.beads
        potential = (
            self.potentials["DISPERSION"]
            if "DISPERSION" in self.potentials.keys()
            else self.potentials["1BPSDISPERSION"]
        )
        LOGGER.info("Adding dispersionforce terms for %s", self.name)
        for bead_id in sorted(beads_by_id.keys()):
            potential.add_force(beads_by_id[bead_id])

    def _update_exclusions(self):
        """"""
        beads_by_id = self.beads
        non_bonded_potential = None
        coulomb_potential = None
        dispersion_potential = None
        if (
            "NONBONDED" in self.potentials.keys()
            or "1BPSNONBONDED" in self.potentials.keys()
        ):

            non_bonded_potential = (
                self.potentials["NONBONDED"]
                if "NONBONDED" in self.potentials.keys()
                else self.potentials["1BPSNONBONDED"]
            )
        else:
            if (
                "COULOMB" in self.potentials.keys()
                or "1BPSCOULOMB" in self.potentials.keys()
            ):
                coulomb_potential = (
                    self.potentials["COULOMB"]
                    if "COULOMB" in self.potentials.keys()
                    else self.potentials["1BPSCOULOMB"]
                )
            if (
                "DISPERSION" in self.potentials.keys()
                or "1BPSDISPERSION" in self.potentials.keys()
            ):
                dispersion_potential = (
                    self.potentials["DISPERSION"]
                    if "DISPERSION" in self.potentials.keys()
                    else self.potentials["1BPSDISPERSION"]
                )
        for bonding_pair in self.bonding_pairs:
            if non_bonded_potential is not None:
                non_bonded_potential.add_exclusion(
                    beads_by_id[bonding_pair[0]], beads_by_id[bonding_pair[-1]]
                )
            if coulomb_potential is not None:
                coulomb_potential.add_exclusion(
                    beads_by_id[bonding_pair[0]], beads_by_id[bonding_pair[-1]]
                )
            if dispersion_potential is not None:
                dispersion_potential.add_exclusion(
                    beads_by_id[bonding_pair[0]], beads_by_id[bonding_pair[-1]]
                )
        for angle_trio in self.angular_trios:
            if non_bonded_potential is not None:
                non_bonded_potential.add_exclusion(
                    beads_by_id[angle_trio[0]], beads_by_id[angle_trio[-1]]
                )
            if coulomb_potential is not None:
                coulomb_potential.add_exclusion(
                    beads_by_id[angle_trio[0]], beads_by_id[angle_trio[-1]]
                )
            if dispersion_potential is not None:
                dispersion_potential.add_exclusion(
                    beads_by_id[angle_trio[0]], beads_by_id[angle_trio[-1]]
                )
        for dihedral_quartet in self.dihedral_quartets:
            if non_bonded_potential is not None:
                non_bonded_potential.add_exclusion(
                    beads_by_id[dihedral_quartet[0]], beads_by_id[dihedral_quartet[-1]]
                )
            if coulomb_potential is not None:
                coulomb_potential.add_exclusion(
                    beads_by_id[dihedral_quartet[0]], beads_by_id[dihedral_quartet[-1]]
                )
            if dispersion_potential is not None:
                dispersion_potential.add_exclusion(
                    beads_by_id[dihedral_quartet[0]], beads_by_id[dihedral_quartet[-1]]
                )

    @property
    def centre_of_mass(self):
        """"""
        return geometryutils.calculate_mass_centroid_vector(
            self.ordered_particle_positions, self.ordered_particle_masses
        )

    @property
    def geometric_centroid(self):
        """"""
        return geometryutils.calculate_geometric_centroid_vector(
            self.ordered_particle_positions
        )

    @property
    def minimum_coordinates(self):
        """"""
        ordered_positions = np.array(self.ordered_particle_positions)
        x_value = np.min(ordered_positions.T[0])
        y_value = np.min(ordered_positions.T[1])
        z_value = np.min(ordered_positions.T[2])
        return {
            "x": x_value,
            "y": y_value,
            "z": z_value,
            "min": np.min([x_value, y_value, z_value]),
        }

    @property
    def maximum_coordinates(self):
        """"""
        ordered_positions = np.array(self.ordered_particle_positions)
        x_value = np.max(ordered_positions.T[0])
        y_value = np.max(ordered_positions.T[1])
        z_value = np.max(ordered_positions.T[2])
        return {
            "x": x_value,
            "y": y_value,
            "z": z_value,
            "max": np.max([x_value, y_value, z_value]),
        }

    @property
    def molecule_dimensions(self):
        """"""
        return self.dimensions

    @property
    def dimensions(self):
        """"""
        x_length = self.maximum_coordinates["x"] - self.minimum_coordinates["x"]
        y_length = self.maximum_coordinates["y"] - self.minimum_coordinates["y"]
        z_length = self.maximum_coordinates["z"] - self.minimum_coordinates["z"]
        return np.array([x_length, y_length, z_length])

    @property
    def molecule_length(self):
        """"""
        return (
            len(self.monomers)
            * onebpadata.bl
            * unit.nanometer.conversion_factor_to(unit.angstrom)
        )

    def translate(self, translation_vector):
        """"""
        translated_monomers = {
            monomer_id: monomer.translate(translation_vector)
            for monomer_id, monomer in self.monomers.items()
        }
        return OnebpaProtein(
            self.name,
            monomers=translated_monomers,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
        )

    def translate_self(self, translation_vector):
        """"""
        translated_monomers = [
            monomer.translate_self(translation_vector)
            for monomer in self.monomers.values()
        ]

    def rotate(self, rotation_matrix):
        """"""
        rotated_monomers = {
            monomer_id: monomer.rotate(rotation_matrix)
            for monomer_id, monomer in self.monomers.items()
        }
        return OnebpaProtein(
            self.name,
            monomers=rotated_monomers,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
        )

    def rotate_self(self, rotation_matrix):
        """"""
        rotated_monomers = [
            monomer.rotate_self(rotation_matrix) for monomer in self.monomers.values()
        ]

    def create_copy(
        self,
        bead_id_start=None,
        monomer_id_start=None,
        chain_id=None,
        molecule_id=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_1BPS),
    ):
        """"""
        new_monomers = {}
        if bead_id_start is None and monomer_id_start is None:
            bead_id_start = self.bead_index_range["start"]
            monomer_id_start = bead_id_start
        elif monomer_id_start is not None:
            monomer_id_start = monomer_id_start
            bead_id_start = monomer_id_start
        elif bead_id_start is not None:
            monomer_id_start = bead_id_start
            bead_id_start = bead_id_start
        if chain_id is None:
            chain_id = self._chain_id
        if molecule_id is None:
            molecule_id = self.molecule_id
        LOGGER.debug(
            "ID start: %d Chain ID: %d Molecule ID: %d",
            bead_id_start,
            chain_id,
            molecule_id,
        )
        for position, old_monomer_id in enumerate(sorted(self.monomers.keys())):
            new_monomer_id = monomer_id_start + position
            new_monomers[new_monomer_id] = self.monomers[old_monomer_id].create_copy(
                new_monomer_id, chain_id
            )
        new_bondmap = generate_onebpa_protein_bondmap(
            len(new_monomers), index_start=bead_id_start
        )
        return OnebpaProtein(
            self.name,
            monomers=new_monomers,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
        )

    def to_pdb(self):
        """"""
        pdb_contents = """{:s}
{:s}
TER
""".format(
            self.beads_to_pdb(), self.bonds_to_pdb()
        )
        return pdb_contents

    def beads_to_pdb(self):
        """"""
        bead_pdb_lines = [
            self.monomers[index].to_pdb() for index in sorted(self.monomers.keys())
        ]
        return "\n".join(bead_pdb_lines)

    def bonds_to_pdb(self):
        """"""
        bond_pdb_lines = [
            Bond.to_pdb_conect(self.beads[bond_pair[0]], self.beads[bond_pair[1]])
            for bond_pair in sorted(self.bonding_pairs)
        ]
        return "\n".join(bond_pdb_lines)

    def to_itp(self, name, nrexcl=1):
        """"""
        if self.bead_index_range["start"] == 0:
            monomer_itp_block = self.monomers_to_itp()
            bond_itp_block = self.bonds_to_itp()
            angle_itp_block = self.angles_to_itp()
            dihedral_itp_block = self.dihedrals_to_itp()
            vsite_itp_block = self.vsites_to_itp()
            
            itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name}	    {nrexcl}

[ atoms ]
; nr type resnr residue atom cgnr
{monomer_itp_block:s}

[ bonds ]
; i \t j \t funct \t c0 \t c1
{bond_itp_block:s}

[ angles ]
; ai \t aj \t ak \t funct \t table_number \t k(kJ/mol)
{angle_itp_block:s}

[ dihedrals ]
; ai \t aj \t ak \t al \t funct \t table_number \t k(kJ/mol)
{dihedral_itp_block:s}

[ virtual_sites2 ]
; ai \t aj \t ak \t func \t a
{vsite_itp_block:s}

"""
            return itp_contents
        else:
            mol_zero_beadindex = self.create_copy(
                bead_id_start=0, potentials=copy.deepcopy(self.potentials)
            )
            return mol_zero_beadindex.to_itp(name, nrexcl=nrexcl)

    def monomers_to_itp(self):
        """"""
        monomers_itp_lines = [
            self.monomers[index].to_itp() for index in sorted(self.monomers.keys())
        ]
        return "\n".join(monomers_itp_lines)

    def bonds_to_itp(self):
        """"""
        bonds_itp_lines = [
            self._bond_to_itp(bond_pair) for bond_pair in self.bonding_pairs
        ]
        return "\n".join(bonds_itp_lines)

    def _bond_to_itp(self, bond_indices):
        """"""
        particle1 = self.beads[bond_indices[0]]
        particle2 = self.beads[bond_indices[1]]
        bonded_potential_key = (
            "1BPSBONDING" if "1BPSBONDING" in self.potentials.keys() else "BONDING"
        )
        return self.potentials[bonded_potential_key].to_itp(particle1, particle2)

    def angles_to_itp(self):
        """"""
        angles_itp_lines = [
            self._angle_to_itp(angle_indices) for angle_indices in self.angular_trios
        ]
        return "\n".join(angles_itp_lines)

    def _angle_to_itp(self, angle_indices):
        """"""
        particle1 = self.beads[angle_indices[0]]
        particle2 = self.beads[angle_indices[1]]
        particle3 = self.beads[angle_indices[2]]
        angle_potential_key = (
            "1BPSANGULAR" if "1BPSANGULAR" in self.potentials.keys() else "ANGULAR"
        )
        return self.potentials[angle_potential_key].to_itp(
            particle1, particle2, particle3
        )

    def dihedrals_to_itp(self):
        """"""
        dihedrals_itp_lines = [
            self._dihedral_to_itp(dihedral_indices)
            for dihedral_indices in self.dihedral_quartets
        ]
        return "\n".join(dihedrals_itp_lines)

    def _dihedral_to_itp(self, dihedral_indices):
        """"""
        particle1 = self.beads[dihedral_indices[0]]
        particle2 = self.beads[dihedral_indices[1]]
        particle3 = self.beads[dihedral_indices[2]]
        particle4 = self.beads[dihedral_indices[3]]
        dihedral_potential_key = (
            "1BPSDIHEDRAL" if "1BPSDIHEDRAL" in self.potentials.keys() else "DIHEDRAL"
        )
        return self.potentials[dihedral_potential_key].to_itp(
            particle1, particle2, particle3, particle4
        )
    def vsites_to_itp(self):
        """"""
        vsite_itp_lines = []
        vsite_type=1 # Type number of the Vsite defined by GROMACS
        vsite_parameters=[0.5] # parameters for defining the virtual site
        
        vsite_itp_lines = [
                self._vsite_to_itp(vsite_id,vsite_type,vsite_parameters) for vsite_id in self.vsites
                ]
        return "\n".join(vsite_itp_lines)

    def _vsite_to_itp(self,vsite_index,vsite_type,vsite_parameters):
        """"""
        defining_patricles_str=""
        for def_part in self.vsites[vsite_index].defining_particles:
            defining_patricles_str = defining_patricles_str+str(def_part) + "\t"
            
        vsite_params_str=""
        for param in vsite_parameters:
            vsite_params_str = vsite_params_str + str(param) + "\t"
        
        return f"{vsite_index+1:d} \t {defining_patricles_str:s} {str(vsite_type):s} \t {vsite_params_str:s}"

    def to_ndx(self, chain_name="POLYSACCH", **kwargs):
        """"""
        ndx_contents = {}

        indices = [str(bead + 1) for bead in self.beads.keys()]
        ndx_contents[chain_name] = indices
        return ndx_contents

    def to_topology(self, **kwargs):
        """"""
        return self._topology

    def serialize(self):
        """"""
        serialisation = {"name": self.name}
        serialisation["potentials"] = {
            key: value.serialize() for key, value in self.potentials.items()
        }
        serialisation["monomers"] = {
            key: value.serialize() for key, value in self.monomers.items()
        }
        serialisation["bonds"] = self.bondmap.serialize()
        return serialisation
