# -*- coding: utf-8 -*-
"""
Ligand class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
import numpy as np
import openmm.unit as unit
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.abstract.molecule import Molecule
from bpmsimulator.classes.abstract.beadgroup import BeadGroup
from bpmsimulator.classes.abstract import gromacsapi
from bpmsimulator.classes.bond.bond import Bond
from bpmsimulator.utils.pdbutils import hybrid36_serial


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class Ligand(
        Molecule,
        BeadGroup,
        gromacsapi.GromacsMoleculeApi,
        gromacsapi.GromacsPotentialApi,
        ):
    ""
    
    def __init__(
        self,
        name,
        beads=None,
        bondmap=None,
        potentials={},
        chain_id=None,
        molecule_id=None,
        bead_type=None,
        ligand_type=None
        ):
        ""
        self._name = name
        self._beads =beads
        self._bondmap = bondmap
        self._potentials = potentials
        self._bead_type = bead_type
        if chain_id is None:
            chain_id = "A"
        self._chain_id = chain_id
        if molecule_id is None:
            molecule_id = 0
        self._molecule_id = molecule_id
        if ligand_type is None:
            ligand_type = "LLL"
        self._ligand_type = ligand_type

    def __eq__(self, other):
        """"""
        if not isinstance(other, Ligand):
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
        if not isinstance(other, Ligand):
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
    def bead_type(self):
        """"""
        return self._bead_type
    @property
    def ligand_type(self):
        """"""
        return self._ligand_type

    @property
    def chain_id(self):
        """"""
        return self._chain_id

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
        return {bead.id: bead.position for bead in self.beads.values()}

    @property
    def ordered_particle_positions(self):
        """"""
        return [self.particle_positions[bead_id] for bead_id in sorted(self.particle_positions.keys())]

    @property
    def particle_masses(self):
        """"""
        return {bead.id: bead.mass for bead in self.beads.values()}

    @property
    def ordered_particle_masses(self):
        """"""
        return [self.particle_masses[bead_id] for bead_id in sorted(self.particle_masses.keys())]
    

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
            self.dimensions.dot(self.dimensions)**0.5
        )
    
    def translate(self, translation_vector):
        """"""
        translated_beads = {
            bead_id: bead.translate(translation_vector)
            for bead_id, bead in self.beads.items()
        }
        return Ligand(
            self.name,
            beads=translated_beads,
            bondmap=self.bondmap,
            potentials=self.potentials,
            chain_id=self._chain_id,
            molecule_id=self.molecule_id,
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
        return Ligand(
            self.name,
            beads=rotated_beads,
            bondmap=self.bondmap,
            potentials=self.potentials,
            chain_id=self._chain_id,
            molecule_id=self.molecule_id,
            bead_type=self.bead_type
        )


    def rotate_self(self, rotation_matrix):
        """"""
        rotated_beads = [
            bead.rotate_self(rotation_matrix) for bead in self.beads.values()
        ]

    def create_copy(
        self,
        bead_id_start=None,
        monomer_id_start=None,
        chain_id=None,
        molecule_id=None,
        potentials={},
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
            "ID start: %d Chain ID: %d Molecule ID: %d",
            bead_id_start,
            chain_id,
            molecule_id,
        )
        new_beads = {}
        offset = bead_id_start-self.bead_index_range["start"]
        for bead_id, bead in self.beads.items():
            new_beads[bead_id+offset] = bead.create_copy(bead_id+offset)
        new_bondmap = self.bondmap.create_copy(bead_id_start-self.bead_index_range["start"])
        return Ligand(
            self.name,
            beads=new_beads,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
            bead_type=self.bead_type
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
            self.ligand_type,
            self.chain_id, #chainID
            bead.id + 1,
            "",
            bead.position[0],
            bead.position[1],
            bead.position[2],
            1.00,
            0.00,
        ]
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
            beads_itp_block = self.beads_to_itp()
            bond_itp_block = self.bonds_to_itp()
            angle_itp_block = self.angles_to_itp()
            dihedral_itp_block = self.dihedrals_to_itp()
            stacking_itp_block = self.stacking_to_itp()
            stacking_exclusions_itp_block = self.stacking_exclusions_to_itp()
            itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name}	    {nrexcl}

[ atoms ]
; nr type resnr residue atom cgnr
{beads_itp_block:s}

[ bonds ]
; i  j funct   c0       c1
{bond_itp_block:s}

{angle_itp_block:s}

{dihedral_itp_block:s}

{stacking_itp_block:s}

{stacking_exclusions_itp_block:s}

"""
            return itp_contents
        else:
            mol_zero_beadindex = self.create_copy(
                bead_id_start=0, potentials=copy.deepcopy(self.potentials)
            )
            return mol_zero_beadindex.to_itp(name, nrexcl=nrexcl)

    def beads_to_itp(self):
        ""
        bead_itps = []
        for bead_id in sorted(self.beads.keys()):
            bead = self.beads[bead_id]
            bead_itps.append(f"{bead.id+1:d} \t {bead.name:s} \t {bead.id+1:d} \t {self.ligand_type:s} \t {bead.name:s} \t {bead.id+1:d}")
        return "\n".join(bead_itps)
    
    def bonds_to_itp(self):
        ""
        bonds_itp_lines = [
            self._bond_to_itp(bond_pair) for bond_pair in self.bonding_pairs
        ]
        return "\n".join(bonds_itp_lines)

    def _bond_to_itp(self, bond_indices):
        """"""
        particle1 = self.beads[bond_indices[0]]
        particle2 = self.beads[bond_indices[1]]
        bonded_potential_key = (
            f"{self.bead_type}BONDING" if f"{self.bead_type}BONDING" in self.potentials.keys() else "BONDING"
        )
        return self.potentials[bonded_potential_key].to_itp(particle1, particle2)

    def angles_to_itp(self):
        """"""
        if self.name not in self.bondmap._ignore_angles:
            angles_itp_lines = [
                self._angle_to_itp(angle_indices) for angle_indices in self.angular_trios
            ]
            angle_itp_block = "\n".join(angles_itp_lines)
            return f'''[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
{angle_itp_block:s}'''

    def _angle_to_itp(self, angle_indices):
        """"""
        particle1 = self.beads[angle_indices[0]]
        particle2 = self.beads[angle_indices[1]]
        particle3 = self.beads[angle_indices[2]]
        angle_potential_key = (
            f"{self.bead_type}ANGULAR" if f"{self.bead_type}ANGULAR" in self.potentials.keys() else "ANGULAR"
        )
        return self.potentials[angle_potential_key].to_itp(
            particle1, particle2, particle3
        )

    def dihedrals_to_itp(self):
        """"""
        if self.name not in self.bondmap._ignore_dihedrals:
            dihedrals_itp_lines = [
                self._dihedral_to_itp(dihedral_indices)
                for dihedral_indices in self.dihedral_quartets
            ]
            dihedral_itp_block = "\n".join(dihedrals_itp_lines)
            return f'''[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
{dihedral_itp_block}'''
        else:
            return ""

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

    def stacking_to_itp(self):
        """"""
        if len(self.bondmap._stacking_interactions)>0:
            nonbonded_lines = [
                self._stacking_to_itp(base_indices)
                for base_indices in self.bondmap._stacking_interactions
                ]
            stacking_itp = "\n".join(nonbonded_lines)
            return f'''[pairs]
; i j type V W
{stacking_itp:s}'''
        else:
            return ""

    def _stacking_to_itp(self, base_indices):
        """"""
        return self.potentials["NONBONDED"].base_stacking_pairs_to_itp(base_indices)

    def stacking_exclusions_to_itp(self):
        """"""
        if len(self.bondmap._stacking_interactions)>0:
            exclusion_lines = [
                self._stacking_exclusions_to_itp(base_indices)
                for base_indices in self.bondmap._stacking_interactions
            ]
            exclusions_itp = "\n".join(exclusion_lines)
            return f'''[exclusions]
;i j
{exclusions_itp:s}'''
        else:
            return ""

    def _stacking_exclusions_to_itp(self, base_indices):
        """"""
        return self.potentials["NONBONDED"].base_stacking_exclusions_to_itp(
            base_indices
        )

    def to_ndx(self, chain_name="CHAIN", **kwargs):
        """"""
        ndx_contents = {}

        # ndx_contents += "\n[{}]\n".format(chain_name)
        indices = [str(bead + 1) for bead in self.beads.keys()]
        # ndx_contents += textwrap.fill("\t".join(indices)) +"\n"
        ndx_contents[chain_name] = indices
        return ndx_contents
    
    def serialize(self):
        ""
        serialisation = {"name": self.name}
        serialisation["potentials"] = {
            key: value.serialize() for key, value in self.potentials.items()
        }
        serialisation["beads"] = {
            key: value.serialize() for key, value in self.beads.items()
        }
        serialisation["bonds"] = self.bondmap.serialize()
        return serialisation
