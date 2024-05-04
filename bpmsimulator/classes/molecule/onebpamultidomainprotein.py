# -*- coding: utf-8 -*-
"""
1BPA Multi domain Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
import numpy as np
import openmm.unit as unit
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.abstract.polymer import Polymer
from bpmsimulator.classes.abstract.protein import Protein
from bpmsimulator.classes.abstract.molecule import Molecule, FoldedDomain
from bpmsimulator.classes.abstract.beadgroup import BeadGroup
from bpmsimulator.classes.abstract import gromacsapi
from bpmsimulator.classes.bond.bond import Bond
from bpmsimulator.classes.molecule.domain.onebpacationpidomain import (
    DEFAULT_POTENTIALS,
)

import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)

class OneBPAMultiDomainProtein(
        Molecule,
        BeadGroup,
        Polymer,
        Protein,
        gromacsapi.GromacsMoleculeApi,
        gromacsapi.GromacsPotentialApi,

        ):
    ""
    
    def __init__(
        self,
        name,
        domains=None,
        bondmap=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS),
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
        
    def __eq__(self, other):
        """"""
        if not isinstance(other, OneBPAMultiDomainProtein):
            return False

        if (
            self.name == other.name
            and self.bondmap == other.bondmap
            and self.beads == other.beads
        ):
            return all(
                self.potentials[pot].serialize() == other.potentials[pot].serialize()
                for pot in self.potentials.keys()
            )
        else:
            return False

    def has_same_topology(self, other):
        """"""
        if not isinstance(other, OneBPAMultiDomainProtein):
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
        [monomers.update(domain.monomers) for domain in self.domains.values() if isinstance(domain, Polymer)]
        return monomers

    @property
    def beads(self):
        """"""
        beads = {}
        for domain in self.domains.values():
            beads.update(domain.beads)
        return beads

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
        for bead_id in sorted(self.beads.keys()):
            ordered_positions.append(self.beads[bead_id].position)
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
        for bead_id in sorted(self.beads.keys()):
            ordered_masses.append(self.beads[bead_id].mass)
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

    def disulphide_links(self):
        """"""
        raise ValueError("Not implemented in 1BPA model")
    
    @property
    def openmm_chain_positions(self):
        """"""
        return list(self.domains.values())[0].openmm_chain_positions
    
    def _add_residues(self, topology, chain):
        """"""
        list(self.domains.values())[0]._add_residues(topology, chain)

    def _add_bonds(self, topology):
        """"""
        list(self.domains.values())[0]._add_bonds(topology)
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
        translated_domains = {
            domain_id: domain.translate(translation_vector)
            for domain_id, domain in self.domains.items()
        }
        return OneBPAMultiDomainProtein(
            self.name,
            domains=translated_domains,
            bondmap=self.bondmap,
            potentials=self.potentials,
            chain_id=self._chain_id,
            molecule_id=self.molecule_id,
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
        return OneBPAMultiDomainProtein(
            self.name,
            domains=rotated_domains,
            bondmap=self.bondmap,
            potentials=self.potentials,
            chain_id=self._chain_id,
            molecule_id=self.molecule_id,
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
        potentials=copy.deepcopy(DEFAULT_POTENTIALS),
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
        return OneBPAMultiDomainProtein(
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
                            potentials=copy.deepcopy(DEFAULT_POTENTIALS)):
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
        bead_pdb_blocks = {
            domain.bead_index_range["start"]: domain.beads_to_pdb() for domain in self.domains.values()
            }
        
        return "\n".join([bead_pdb_blocks[index] for index in sorted(bead_pdb_blocks.keys())])

    def bonds_to_pdb(self):
        """"""
        bond_pdb_lines = [
            Bond.to_pdb_conect(
                self.beads[bond_pair[0]],
                self.beads[bond_pair[1]],
            )
            for bond_pair in sorted(self.bonding_pairs)
        ]
        return "\n".join(bond_pdb_lines)

    def to_itp(self, name, nrexcl=3):
        """"""
        if self.bead_index_range["start"] == 0:
            bead_itp_block = self.beads_to_itp()
            bond_itp_block = self.bonds_to_itp()
            angle_itp_block = self.angles_to_itp()
            dihedral_itp_block = self.dihedrals_to_itp()
            itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name}	    {nrexcl}

[ atoms ]
; nr type resnr residue atom cgnr
{bead_itp_block:s}

[ bonds ]
; i  j funct   c0       c1
{bond_itp_block:s}

{angle_itp_block:s}

{dihedral_itp_block:s}

"""
            return itp_contents
        else:
            mol_zero_beadindex = self.create_copy(
                bead_id_start=0, potentials=copy.deepcopy(self.potentials)
            )
            return mol_zero_beadindex.to_itp(name, nrexcl=nrexcl)

    def _determine_bead_domain(self, bead):
        """Determine which domain the given bead belongs to."""
        for domain_name, domain in self.domains.items():
            if bead.id in domain.beads.keys():
                return domain
        
        
    def beads_to_itp(self):
        """"""
        bead_itp_blocks = {
            domain.bead_index_range["start"]: domain.beads_to_itp() for domain in self.domains.values()
            }
        
        return "\n".join([bead_itp_blocks[index] for index in sorted(bead_itp_blocks.keys())])


    def monomers_to_itp(self):
        """"""
        
        return "\n".join([self.monomers[index].to_itp() for index in sorted(self.monomers.keys())])
        
    def bonds_to_itp(self):
        """"""
        
        domain_bonds = [domain.bonds_to_itp() for domain_name, domain in self.domains.items() if not isinstance(domain, FoldedDomain)]
        
        inter_domain_bond = [self._bond_to_itp(bond_pair) for bond_pair in self.bondmap._inter_domain_bonds.values()]
        domain_constraints = [domain.constraints_to_itp() for domain_name, domain in self.domains.items() if isinstance(domain, FoldedDomain)]
        inter_domain_constraints = [self._constraint_to_itp(constraint_data) for constraint_data in self.bondmap.inter_domain_constraints]
        if len(domain_constraints) >0:
            domain_constraints = [
                "; Bonded Network to constrain system.",
                *domain_constraints
                ]
        return "\n".join([*domain_bonds, *inter_domain_bond, *domain_constraints,
                          *inter_domain_constraints])
        
    def _bond_to_itp(self, bond_indices):
        """"""
        particle1 = self.beads[bond_indices[0]]
        particle2 = self.beads[bond_indices[1]]
        bonded_potential_key = (
            "1BPABONDING" if "1BPABONDING" in self.potentials.keys() else "BONDING"
        )
        return self.potentials[bonded_potential_key].to_itp(particle1, particle2)

    def _constraint_to_itp(self, constraint_data):
        ""

        bonded_potential_key = (
            "1BPABONDING" if "1BPABONDING" in self.potentials else "BONDING"
        )
        return self.potentials[bonded_potential_key].constraint_to_itp(constraint_data)
        

    def angles_to_itp(self):
        """"""
        domain_angles = [domain.angles_to_itp() for domain_name, domain in self.domains.items() if not isinstance(domain, FoldedDomain)]
        inter_domain_angles_data = []
        for domain_names, inter_domain_angles in self.bondmap._inter_domain_angles.items():
            LOGGER.debug(f"Domains: {domain_names} Angles: {inter_domain_angles_data}")
            if (not all(x in self.bondmap._ignore_angles for x in domain_names)):
                LOGGER.debug(f"Inter domain Angle ITP: {inter_domain_angles_data}")
                inter_domain_angles_data.extend([self._angle_to_itp(angle_indices) for angle_indices in inter_domain_angles])
        LOGGER.debug(f"Inter domain Angle ITP: {inter_domain_angles_data}")
        angle_itp = "\n".join([*domain_angles, *inter_domain_angles_data])
        return f'''[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
{angle_itp:s}'''
        
    def _angle_to_itp(self, angle_indices):
        """"""
        particle1 = self.beads[angle_indices[0]]
        particle2 = self.beads[angle_indices[1]]
        particle3 = self.beads[angle_indices[2]]
        angle_potential_key = (
            "1BPAANGULAR" if "1BPAANGULAR" in self.potentials.keys() else "ANGULAR"
        )
        return self.potentials[angle_potential_key].to_itp(
            particle1, particle2, particle3
        )

    def dihedrals_to_itp(self):
        """"""
        domain_dihedrals = [domain.dihedrals_to_itp() for domain_name, domain in self.domains.items() if not isinstance(domain, FoldedDomain)]
        inter_domain_dihedrals_data = []
        for domain_names, inter_domain_dihedrals in self.bondmap._inter_domain_dihedrals.items():
            if (not all(x in self.bondmap._ignore_dihedrals for x in domain_names)):
                inter_domain_dihedrals_data.extend([self._dihedral_to_itp(dihedral_indices) for dihedral_indices in inter_domain_dihedrals if self._majority_isfolded(dihedral_indices)])
        dihedral_itp = "\n".join([*domain_dihedrals, *inter_domain_dihedrals_data])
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
            "1BPADIHEDRAL" if "1BPADIHEDRAL" in self.potentials.keys() else "DIHEDRAL"
        )
        return self.potentials[dihedral_potential_key].to_itp(
            particle1, particle2, particle3, particle4
        )

    

    def _majority_isfolded(self, residue_indices):
        ""
        is_folded = [self.monomers[index].is_folded if index in self.monomers.keys() else True for index in residue_indices]
        if sum(is_folded)/float(len(is_folded)) <= 0.5:
            return True
        else:
            return False

    def to_ndx(self, chain_name="CHAIN", **kwargs):
        """"""
        ndx_contents = {}

        # ndx_contents += "\n[{}]\n".format(chain_name)
        indices = [str(bead + 1) for bead in self.beads.keys()]
        # ndx_contents += textwrap.fill("\t".join(indices)) +"\n"
        ndx_contents[chain_name] = indices
        return ndx_contents

    def to_topology(self, **kwargs):
        """"""
        return list(self.domains.values())[0].to_topology(**kwargs)
    def serialize(self):
        ""
        serialisation = {"name": self.name}
        serialisation["potentials"] = {
            key: value.serialize() for key, value in self.potentials.items()
        }
        serialisation["monomers"] = {
            key: value.serialize() for key, value in self.monomers.items()
        }
        serialisation["bonds"] = self.bondmap.serialize()
        return serialisation