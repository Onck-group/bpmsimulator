# -*- coding: utf-8 -*-
"""
Folded Nucleic acid class.

:Authors:
    Mark Driver <mdd31>
    Martijn Feenstra <>
"""


import logging
import copy
from bpmsimulator.classes.abstract.molecule import FoldedMolecule
from bpmsimulator.generators.bondmapgenerator import generate_threespn_na_bondmap
from bpmsimulator.generators.constraintmapgenerator import create_constraint_map
from bpmsimulator.classes.molecule.threebpnnucleicacid import (
    ThreeBPNNucleicAcid,
    DEFAULT_POTENTIALS,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


class FoldedThreeBPNNucleicAcid(ThreeBPNNucleicAcid, FoldedMolecule):
    """Class for folded 3BPN nucleic acid structure."""

    def __init__(
        self,
        name,
        monomers=None,
        bondmap=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS),
        chain_id=None,
        molecule_id=None,
        update_potential_values=False,
        constraint_map=None,
        constraint_distance=0.0,
    ):
        """"""
        self._name = name
        self._monomers = monomers
        self._bondmap = bondmap
        LOGGER.debug(f"Monomers: {self.monomers.keys()}")
        LOGGER.debug(f"Beads: {self.beads.keys()}")
        LOGGER.debug(f"Bondmap: {self.bondmap.bonding_pairs}")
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
        if constraint_map is None:
            constraint_map = self._create_constraint_map()
        self._constraint_map = constraint_map
        self._constraint_distance = constraint_distance

    def __eq__(self, other):
        """"""
        if not isinstance(other, FoldedThreeBPNNucleicAcid):
            return False

        if super().__eq__(other):
            return self.constraint_map == other.constraint_map
        else:
            return False

    def _create_constraint_map(self):
        """"""
        return create_constraint_map(sorted(self.beads.values(), key=lambda x: x.id))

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
        return FoldedThreeBPNNucleicAcid(
            self.name,
            monomers=translated_monomers,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
            constraint_map=self.constraint_map,
            constraint_distance=self.constraint_distance,
        )

    def rotate(self, rotation_matrix):
        """"""
        rotated_monomers = {
            monomer_id: monomer.rotate(rotation_matrix)
            for monomer_id, monomer in self.monomers.items()
        }
        return FoldedThreeBPNNucleicAcid(
            self.name,
            monomers=rotated_monomers,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
            constraint_map=self.constraint_map,
            constraint_distance=self.constraint_distance,
        )

    def create_copy(
        self,
        monomer_id_start=None,
        bead_id_start=None,
        chain_id=None,
        molecule_id=None,
        potentials=None,
    ):
        """"""
        new_monomers = {}
        if bead_id_start is None:
            bead_id_start = self.bead_index_range["start"]
        if monomer_id_start is None:
            monomer_id_start = min(self.monomers.keys())
        if chain_id is None:
            chain_id = self._chain_id
        if molecule_id is None:
            molecule_id = self.molecule_id
        LOGGER.debug(
            "Bead ID start: %d Monmer ID start: %d Chain ID: %d Molecule ID: %d",
            bead_id_start,
            monomer_id_start,
            chain_id,
            molecule_id,
        )
        phosphate_start = (
            False if len(self.monomers[min(self.monomers.keys())].beads) == 2 else True
        )
        for index, old_monomer_id in enumerate(sorted(self.monomers.keys())):
            new_monomer_id = monomer_id_start + index
            if phosphate_start:
                monomer_bead_id_start = bead_id_start + 3 * index
            else:
                monomer_bead_id_start = (
                    bead_id_start if index == 0 else bead_id_start + 3 * index - 1
                )

            LOGGER.info(
                "new monomer id: %d new bead start: %d", new_monomer_id, bead_id_start
            )
            new_monomers[new_monomer_id] = self.monomers[old_monomer_id].create_copy(
                new_monomer_id, chain_id, monomer_bead_id_start
            )

        new_bondmap = generate_threespn_na_bondmap(
            len(self.monomers),
            index_start=bead_id_start,
            phosphate_start=phosphate_start,
        )
        LOGGER.info("new bondmap: %s", new_bondmap.bondmap.adj)

        return FoldedThreeBPNNucleicAcid(
            self.name,
            monomers=new_monomers,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
            constraint_map=None,
            constraint_distance=self.constraint_distance,
        )

    def constraints_to_itp(self):
        """"""
        constraint_lines = []
        bonded_potential_key = (
            "3BPNBONDING" if "3BPNBONDING" in self.potentials else "BONDING"
        )
        for constraint in self.constraint_map.constraint_list_by_distance(
            self.constraint_distance, exclusions_list=self.bondmap.exclusion_pairs
        ):
            constraint_lines.append(
                self.potentials[bonded_potential_key].constraint_to_itp(constraint)
            )
        return "\n".join(constraint_lines)

    def to_itp(self, name, nrexcl=2):
        """"""
        # TODO: update to include constraints block.
        if "NONBONDED" in self.potentials.keys():
            if self.potentials["NONBONDED"]._onebpa:
                nrexcl = 3
        if self.bead_index_range["start"] == 0:
            monomer_itp_block = self.monomers_to_itp()
            LOGGER.info(f"bonding pairs: {self.bonding_pairs}")
            bond_itp_block = self.bonds_to_itp()
            angle_itp_block = self.angles_to_itp()
            base_stacking_itp_block = self.base_stacking_to_itp()
            base_stacking_exclusions_itp_block = self.base_stacking_exclusions_to_itp()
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


[pairs]
; i j type V W
{base_stacking_itp_block:s}

[exclusions]
;i j
{base_stacking_exclusions_itp_block:s}
"""
            return itp_contents
        else:
            mol_zero_beadindex = self.create_copy(
                monomer_id_start=0,
                bead_id_start=0,
                potentials=copy.deepcopy(self.potentials),
            )
            return mol_zero_beadindex.to_itp(name, nrexcl=nrexcl)
