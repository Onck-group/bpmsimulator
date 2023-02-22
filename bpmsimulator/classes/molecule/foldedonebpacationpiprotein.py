# -*- coding: utf-8 -*-
"""
Folded 1BPA cation pi Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
from bpmsimulator.classes.abstract.molecule import FoldedMolecule
from bpmsimulator.generators.bondmapgenerator import generate_onebpa_protein_bondmap
from bpmsimulator.generators.constraintmapgenerator import create_constraint_map
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import (
    OnebpaAnglePotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import (
    OnebpaDihedralPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpanonbondedcationpipotential import (
    OnebpaNonbondedCationPiPotential,
)
from bpmsimulator.classes.molecule.onebpacationpiprotein import (
    OneBPACationPiProtein,
    DEFAULT_POTENTIALS,
)
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class FoldedOneBPACationPiProtein(OneBPACationPiProtein, FoldedMolecule):
    """"""

    def __init__(
        self,
        name,
        monomers=None,
        bondmap=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS),
        chain_id=None,
        molecule_id=None,
        update_potential_values=True,
        constraint_map=None,
        constraint_distance=0.0,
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
        self._topology, self._chain = self._openmm_topology_chain(
            chain_id, update_potential_values
        )
        self._constraint_distance = constraint_distance
        if constraint_map is None:
            constraint_map = self._create_constraint_map()
        self._constraint_map = constraint_map
        self._constraint_distance = constraint_distance


    def __repr__(self):
        """"""
        return f"""FoldedOnebpaCationPiProtein({self.name}, moonomers={self.monomers}, bondmap={self.bondmap},
                 potentials=self.potentials,
                 chain_id={self._chain_id}, molecule_id={self.molecule_id},
                 constraint_distance={self.constraint_distance}
                 )"""

    def __eq__(self, other):
        """"""
        if not isinstance(other, FoldedOneBPACationPiProtein):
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
        if not isinstance(other, FoldedOneBPACationPiProtein):
            return False

        if self.name == other.name and len(self.beads) == len(other.beads):
            return self._has_same_bead_sequence(other)
        else:
            return False

    def _create_constraint_map(self):
        """"""
        return create_constraint_map(sorted(self.beads.values(), key=lambda x: x.id),self.constraint_distance)

    @property
    def constraint_map(self):
        """"""
        return self._constraint_map

    @property
    def constraint_distance(self):
        """"""
        return self._constraint_distance

    def translate(self, translation_vector):
        """"""
        translated_monomers = {
            monomer_id: monomer.translate(translation_vector)
            for monomer_id, monomer in self.monomers.items()
        }
        return FoldedOneBPACationPiProtein(
            self.name,
            monomers=translated_monomers,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
            constraint_distance=self.constraint_distance,
        )

    def rotate(self, rotation_matrix):
        """"""
        rotated_monomers = {
            monomer_id: monomer.rotate(rotation_matrix)
            for monomer_id, monomer in self.monomers.items()
        }
        return FoldedOneBPACationPiProtein(
            self.name,
            monomers=rotated_monomers,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
            constraint_distance=self.constraint_distance,
        )

    def create_copy(
        self,
        bead_id_start=None,
        monomer_id_start=None,
        chain_id=None,
        molecule_id=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS),
    ):
        """"""
        new_monomers = {}
        if bead_id_start is None:
            bead_id_start = self.bead_index_range["start"]
        if monomer_id_start is None:
            monomer_id_start = bead_id_start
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
        return FoldedOneBPACationPiProtein(
            self.name,
            monomers=new_monomers,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
            constraint_distance=self.constraint_distance,
        )

    def constraints_to_itp(self):
        """"""
        constraint_lines = []
        bonded_potential_key = (
            "1BPABONDING" if "1BPABONDING" in self.potentials else "BONDING"
        )
        for constraint in self.constraint_map.constraint_list_by_distance(
            self.constraint_distance, exclusions_list=self.bondmap.exclusion_pairs
        ):
            constraint_lines.append(
                self.potentials[bonded_potential_key].constraint_to_itp(constraint)
            )
        return "\n".join(constraint_lines)

    def to_itp(self, name, nrexcl=3):
        """"""
        # TODO: update to include constraints block.
        if self.bead_index_range["start"] == 0:
            monomer_itp_block = self.monomers_to_itp()
            LOGGER.info(f"bonding pairs: {self.bonding_pairs}")
            bond_itp_block = self.bonds_to_itp()
            angle_itp_block = self.angles_to_itp()
            dihedral_itp_block = self.dihedrals_to_itp()
            constraint_block = self.constraints_to_itp()
            itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name:s}	    {nrexcl:d}

[ atoms ]
; nr type resnr residue atom cgnr
{monomer_itp_block:s}

[ bonds ]
; i  j funct   c0       c1
{bond_itp_block:s}
; Bonded Network to constrain system.
{constraint_block:s}

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
{angle_itp_block:s}

[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
{dihedral_itp_block:s}

"""
            return itp_contents
        else:
            mol_zero_beadindex = self.create_copy(
                monomer_id_start=0,
                bead_id_start=0,
                potentials=copy.deepcopy(self.potentials),
            )
            return mol_zero_beadindex.to_itp(name, nrexcl=nrexcl)
