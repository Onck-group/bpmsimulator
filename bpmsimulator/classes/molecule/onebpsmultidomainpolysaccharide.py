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
from bpmsimulator.classes.abstract.molecule import Molecule
from bpmsimulator.classes.abstract.beadgroup import BeadGroup
import bpmsimulator.classes.abstract.gromacsapi as gromacsapi
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.bead.virtualsite import VirtualSite
from bpmsimulator.classes.bond.bond import Bond
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebps.onebps_angle_potential import (
    OneBPSAnglePotential)
from bpmsimulator.classes.potential.onebps.onebps_dihedral_potential import ( 
    OneBPSDihedralPotential)
from bpmsimulator.classes.potential.onebps.onebps_bonded_potential import (
    OneBPSBondedPotential)
from bpmsimulator.classes.potential.onebps.onebps_nonbonded_potential import (
    OnebpsNonbondedPotential)
from bpmsimulator.information import onebps_data

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS_FOR_GROM_1BPS = {"BONDING":OneBPSBondedPotential(),
                                    "ANGULAR":OneBPSAnglePotential(),
                                    "DIHEDRAL":OneBPSDihedralPotential(),
                                    "NONBONDED":OnebpsNonbondedPotential(ion_concentration=150,temperature=300)
                                    }


class OnebpsMultiDomainPolySaccharide(
    Molecule,
    BeadGroup,
    Polymer,
    gromacsapi.GromacsMoleculeApi,
    gromacsapi.GromacsPotentialApi,
):
    """Polysaccharide class"""

    def __init__(
        self,
        name,
        domains=None,
        bondmap=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_1BPS),
        chain_id=None,
        molecule_id=None,
        ):
        ""
        self._name = name
        self._domains = domains
        self._bondmap = bondmap
        
        self._potentials = potentials
        if chain_id is None:
            chain_id = "A"
        self._chain_id = chain_id
        if molecule_id is None:
            molecule_id = 0
        self._molecule_id = molecule_id

    def __repr__(self):
        """"""
        return f"""OnebpsMultiDomainPolySaccharide({self.name}, domains={self.domains}, bondmap={self.bondmap},
                 potentials=self.potentials,
                 chain_id={self._chain_id}, molecule_id={self.molecule_id})"""

    def __eq__(self, other):
        """"""
        if not isinstance(other, OnebpsMultiDomainPolySaccharide):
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
        if not isinstance(other, OnebpsMultiDomainPolySaccharide):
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
    def domains(self):
        """"""
        return self._domains
    @property
    def monomers(self):
        """"""
        monomers = {}
        [monomers.update(domain.monomers) for domain in self.domains.values()]
        return monomers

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
            sum([domain.molecule_length for domain in self.domains.values()])
        )

    def translate(self, translation_vector):
        """"""
        translated_domains = {
            domain_id: domain.translate(translation_vector)
            for domain_id, domain in self.domains.items()
        }
        return OnebpsMultiDomainPolySaccharide(
            self.name,
            domains=translated_domains,
            bondmap=self.bondmap,
            potentials=self.potentials,
            
        )

    def translate_self(self, translation_vector):
        """"""
        translated_domains = [
            domain.translate_self(translation_vector)
            for domain in self.domains.values()
        ]

    def rotate(self, rotation_matrix):
        """"""
        rotated_domains = {
            domain_id: domain.rotate(rotation_matrix)
            for domain_id, domain in self.domains.items()
        }
        return OnebpsMultiDomainPolySaccharide(
            self.name,
            domains=rotated_domains,
            bondmap=self.bondmap,
            potentials=self.potentials,
            
        )

    def rotate_self(self, rotation_matrix):
        """"""
        rotated_domains = [
            domain.rotate_self(rotation_matrix) for domain in self.domains.values()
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
            "ID start: %d Chain ID: %s Molecule ID: %d",
            bead_id_start,
            chain_id,
            molecule_id,
        )
        new_domains = {domain_name: self._create_domain_copy(domain, bead_id_start=bead_id_start,monomer_id_start=monomer_id_start,chain_id=chain_id,molecule_id=molecule_id, potentials=potentials) for domain_name, domain in self.domains.items()}

        new_bondmap = self.bondmap.create_copy(bead_id_start-self.bead_index_range["start"])
        return OnebpsMultiDomainPolySaccharide(
            self.name,
            domains=new_domains,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
        )

    def _create_domain_copy(self, domain, bead_id_start=None,
                            monomer_id_start=None,
                            chain_id=None,
                            molecule_id=None,
                            potentials=copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_1BPS)):
        ""
        if bead_id_start is None and monomer_id_start is None:
            bead_id_start = self.bead_index_range["start"]
            monomer_id_start = bead_id_start
        elif monomer_id_start is not None:
            monomer_id_start = monomer_id_start
            bead_id_start = monomer_id_start
        elif bead_id_start is not None:
            monomer_id_start = bead_id_start
            bead_id_start = bead_id_start
        
        domain_bead_id_start = bead_id_start + (domain.bead_index_range["start"]-self.bead_index_range["start"])
        domain_monomer_id_start = monomer_id_start + (domain.bead_index_range["start"]-self.bead_index_range["start"])
        
        return domain.create_copy(bead_id_start=domain_bead_id_start,
                                  monomer_id_start=domain_monomer_id_start,
                                  chain_id=chain_id,
                                  molecule_id=molecule_id,
                                  potentials=potentials,)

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

    def to_itp(self, name, nrexcl=3):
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
; i  j funct  c0  c1
{bond_itp_block:s}

{angle_itp_block:s}

{dihedral_itp_block:s}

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
        domain_bonds = [domain.bonds_to_itp() for domain_name, domain in self.domains.items() ]
        
        inter_domain_bond = [self._bond_to_itp(bond_pair) for bond_pair in self.bondmap._inter_domain_bonds.values()]
        return "\n".join([*domain_bonds, *inter_domain_bond,])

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
        domain_angles = [domain.angles_to_itp() for domain_name, domain in self.domains.items()]
        # inter_domain_angles_data = []
        # for domain_names, inter_domain_angles in self.bondmap._inter_domain_angles.items():
        #     LOGGER.debug(f"Domains: {domain_names} Angles: {inter_domain_angles_data}")
        #     if not all(x in self.bondmap._ignore_angles for x in domain_names):
        #         LOGGER.debug(f"Inter domain Angle ITP: {inter_domain_angles_data}")
        #         inter_domain_angles_data.extend([self._angle_to_itp(angle_indices) for angle_indices in inter_domain_angles])
        # LOGGER.debug(f"Inter domain Angle ITP: {inter_domain_angles_data}")
        angle_itp = "\n".join([*domain_angles, ])
        return f'''[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
{angle_itp:s}'''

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
        domain_dihedrals = [domain.dihedrals_to_itp() for domain_name, domain in self.domains.items()]
        # inter_domain_dihedrals_data = []
        # for domain_names, inter_domain_dihedrals in self.bondmap._inter_domain_dihedrals.items():
        #     if not all(x in self.bondmap._ignore_dihedrals for x in domain_names):
        #         inter_domain_dihedrals_data.extend([self._dihedral_to_itp(dihedral_indices) for dihedral_indices in inter_domain_dihedrals if self._majority_isfolded(dihedral_indices)])
        dihedral_itp = "\n".join([*domain_dihedrals,
                                  # *inter_domain_dihedrals_data
                                  ])
        return f'''[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
{dihedral_itp:s}'''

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
        domain_vsites = [domain.vsites_to_itp() for domain_name, domain in self.domains.items()]
        vsite_itp = "\n".join(domain_vsites)
        return f'''[ virtual_sites2 ]
; ai \t aj \t ak \t func \t a
{vsite_itp:s}'''
        

    def _vsite_to_itp(self,vsite_index,defining_particles):
        """"""
        defining_patricle1=defining_particles[0]
        defining_patricle2=defining_particles[1]
        return f"{vsite_index+1:d} \t {defining_patricle1+1:d} \t {defining_patricle2+1:d} \t 1 \t 0.5" # mid point between two defining particles

    def to_ndx(self, chain_name="POLYSACCH", **kwargs):
        """"""
        ndx_contents = {}

        for domain in self.domains.values():
            domain_ndx = domain.to_ndx(chain_name=chain_name)
            for name, indices in domain_ndx.items():
                if name in ndx_contents:
                    ndx_contents[name].extend(indices) 
                else:
                    ndx_contents[name] = indices
            
        return ndx_contents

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
