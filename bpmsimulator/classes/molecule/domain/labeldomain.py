# -*- coding: utf-8 -*-
"""
Label Domain.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
import numpy as np
from openmm import app
import openmm.unit as unit
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.abstract.polymer import Polymer
from bpmsimulator.classes.abstract.protein import Protein
from bpmsimulator.classes.abstract.molecule import Domain
from bpmsimulator.classes.abstract.beadgroup import BeadGroup
from bpmsimulator.classes.abstract import gromacsapi
from bpmsimulator.classes.bond.bond import Bond
from bpmsimulator.classes.potential.label.labelbondedpotential import LabelBondedPotential
from bpmsimulator.classes.potential.label.labelanglepotential import LabelAnglePotential
from bpmsimulator.utils.pdbutils import hybrid36_serial



logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)

DEFAULT_POTENTIALS = {
    "BONDING": LabelBondedPotential(),
    "ANGULAR": LabelAnglePotential()
    }

class LabelDomain(
    Domain,
    BeadGroup,
    gromacsapi.GromacsDomainApi,
    gromacsapi.GromacsPotentialApi,

):
    """Protein class"""

    def __init__(
        self,
        name,
        beads=None,
        bondmap=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS),
        chain_id=None,
        molecule_id=None,
        update_potential_values=True,
        label_type=None,
    ):
        """"""
        self._name = name
        self._bondmap = bondmap
        self._beads = beads
        self._potentials = potentials
        if chain_id is None:
            chain_id = "A"
        self._chain_id = chain_id
        if molecule_id is None:
            molecule_id = 0
        self._molecule_id = molecule_id
        if label_type is None:
            label_type = "ALX"
        self._label_type = label_type
        
    def __repr__(self):
        """"""
        return f"""LabelDomain({self.name}, beads={self.beads}, bondmap={self.bondmap},
                  potentials=self.potentials,
                  chain_id={self._chain_id}, molecule_id={self.molecule_id})"""

    def __eq__(self, other):
        """"""
        if not isinstance(other, LabelDomain):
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
        if not isinstance(other, LabelDomain):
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
    def beads(self):
        """"""
        return self._beads

    @property
    def bead_index_range(self):
        """"""
        first_bead_id = min(self.beads.keys())
        last_bead_id = max(self.beads.keys())
        return {"start": first_bead_id, "end": last_bead_id}

    @property
    def particle_positions(self):
        """"""
        positions = {}
        for bead in self.beads.values():
            positions[bead.id] = bead.position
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
        for bead in self.beads.values():
            masses[bead.id] = bead.mass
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
            np.sqrt(self.dimensions.dot(self.dimensions))
            * unit.nanometer.conversion_factor_to(unit.angstrom)
        )

    def translate(self, translation_vector):
        """"""
        translated_beads = {
            bead_id: bead.translate(translation_vector)
            for bead_id, bead in self.beads.items()
        }
        return LabelDomain(
            self.name,
            beads=translated_beads,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
        )

    def translate_self(self, translation_vector):
        """"""
        translated_beads = [
            bead.translate_self(translation_vector)
            for bead in self.beads.values()
        ]

    def rotate(self, rotation_matrix):
        """"""
        rotated_beads = {
            bead_id: bead.rotate(rotation_matrix)
            for bead_id, bead in self.beads.items()
        }
        return LabelDomain(
            self.name,
            beads=rotated_beads,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
        )

    def rotate_self(self, rotation_matrix):
        """"""
        rotated_beads = [
            bead.rotate_self(rotation_matrix) for bead in self.beads.values()
        ]

    def create_copy(
        self,
        bead_id_start=None,
        chain_id=None,
        molecule_id=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS),
        **kwargs
    ):
        """"""
        new_beads = {}
        if bead_id_start is None:
            bead_id_start = self.bead_index_range["start"]
            monomer_id_start = bead_id_start
        if chain_id is None:
            chain_id = "A"
        self._chain_id = chain_id
        if molecule_id is None:
            molecule_id = self.molecule_id
        LOGGER.debug(
            "ID start: %d Chain ID: %s Molecule ID: %d",
            bead_id_start,
            chain_id,
            molecule_id,
        )
        for position, old_bead_id in enumerate(sorted(self.beads.keys())):
            new_bead_id = bead_id_start + position
            new_beads[new_bead_id] = self.beads[old_bead_id].create_copy(
                new_bead_id
            )
        new_bondmap = self.bondmap.create_copy(bead_id_start-self.bead_index_range["start"])
        return LabelDomain(
            self.name,
            beads=new_beads,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
        )


    def beads_to_pdb(self):
        """"""
        bead_pdb_lines = [
            self._bead_to_pdb(self.beads[index]) for index in sorted(self.beads.keys())
        ]
        return "\n".join(bead_pdb_lines)

    def _bead_to_pdb(self, bead):
        ""
        information_list = [
            "ATOM",
            bead.id + 1,
            bead.name,
            "",
            self._label_type,
            self._chain_id, #chainID
            bead.id + 1,
            "",
            bead.position[0],
            bead.position[1],
            bead.position[2],
            1.00,
            0.00,
        ]
        LOGGER.debug(information_list)
        information_list = list(information_list)
        information_list[1] = hybrid36_serial(int(information_list[1]), 5)

        return "{:6s}{:>5s} {:^4s}{:1s}{:3s} {:1s}{:4d}{:1s}   {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}".format(
            *information_list
        )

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
            itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name}	    {nrexcl}

[ atoms ]
; nr type resnr residue atom cgnr
{bead_itp_block:s}

[ bonds ]
; i  j funct   c0       c1
{bond_itp_block:s}

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
{angle_itp_block:s}

"""
            return itp_contents
        else:
            mol_zero_beadindex = self.create_copy(
                bead_id_start=0, potentials=copy.deepcopy(self.potentials)
            )
            return mol_zero_beadindex.to_itp(name, nrexcl=nrexcl)

    def beads_to_itp(self):
        """"""
        bead_itps = []
        for bead_id in sorted(self.beads.keys()):
            bead = self.beads[bead_id]
            bead_itps.append(f"{bead.id+1:d} \t {bead.name:s} \t {bead.id+1:d} \t {self._label_type:s} \t {bead.name:s} \t {bead.id+1:d}")
        return "\n".join(bead_itps)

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
            "LABELBONDING" if "LABELBONDING" in self.potentials.keys() else "BONDING"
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
            "LABELANGULAR" if "LABELANGULAR" in self.potentials.keys() else "ANGULAR"
        )
        return self.potentials[angle_potential_key].to_itp(
            particle1, particle2, particle3
        )


    def monomers_to_itp(self):
        """"""
        return None

    def dihedrals_to_itp(self):
        """"""
        return []

    def to_ndx(self, chain_name="CHAIN", **kwargs):
        """"""
        ndx_contents = {}

        # ndx_contents += "\n[{}]\n".format(chain_name)
        indices = [str(bead + 1) for bead in self.beads.keys()]
        # ndx_contents += textwrap.fill("\t".join(indices)) +"\n"
        ndx_contents[chain_name] = indices
        return ndx_contents


    def serialize(self):
        """"""
        serialisation = {"name": self.name}
        serialisation["potentials"] = {
            key: value.serialize() for key, value in self.potentials.items()
        }
        serialisation["beads"] = {
            key: value.serialize() for key, value in self.beads.items()
        }
        serialisation["bonds"] = self.bondmap.serialize()
        return serialisation

