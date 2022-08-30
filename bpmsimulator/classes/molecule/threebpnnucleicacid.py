# -*- coding: utf-8 -*-
"""
Nucleic acid class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
import numpy as np
from openmm import app
import openmm.unit as unit
import bpmsimulator.information.threebpndata as threebpndata
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.abstract.polymer import Polymer
from bpmsimulator.classes.abstract.molecule import Molecule
from bpmsimulator.classes.abstract.beadgroup import BeadGroup
import bpmsimulator.classes.abstract.gromacsapi as gromacsapi
import bpmsimulator.classes.abstract.openmmapi as openmmapi
from bpmsimulator.classes.bond.bond import Bond
from bpmsimulator.generators.bondmapgenerator import generate_threespn_na_bondmap
import bpmsimulator.forcefieldmakers.threebpnffgenerator as threebpnffgenerator
from bpmsimulator.classes.potential.threebpn.threebpnbondedpotential import (
    ThreebpnBondedPotential,
)
from bpmsimulator.classes.potential.threebpn.threebpnanglepotential import (
    ThreeBPNAnglePotential,
)
from bpmsimulator.classes.potential.threebpn.threebpnnonbondedpotential import (
    ThreebpnNonbondedPotential,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)

DEFAULT_POTENTIALS = {
    "BONDING": ThreebpnBondedPotential(),
    "ANGULAR": ThreeBPNAnglePotential(),
    "NONBONDED": ThreebpnNonbondedPotential(150, 300),
}


class ThreeBPNNucleicAcid(
    Molecule,
    BeadGroup,
    Polymer,
    gromacsapi.GromacsMoleculeApi,
    gromacsapi.GromacsPotentialApi,
    openmmapi.OpenmmMoleculeApi,
):
    """3BPN nucleic acid class."""

    def __init__(
        self,
        name,
        monomers=None,
        bondmap=None,
        potentials={
            "BONDING": ThreebpnBondedPotential(),
            "ANGULAR": ThreeBPNAnglePotential(),
            "NONBONDED": ThreebpnNonbondedPotential(150, 300),
        },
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
        self._topology, self._chain = self._openmm_topology_chain(
            chain_id, update_potential_values
        )

    def __eq__(self, other):
        """"""
        if not isinstance(other, ThreeBPNNucleicAcid):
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
        if not isinstance(other, ThreeBPNNucleicAcid):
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
    def adjacent_bases(self):
        """"""
        adjacent_bases = []
        base_bead_ids = [
            self.monomers[monomer_id].base_bead.id
            for monomer_id in self.monomers.keys()
        ]
        for index in range(len(base_bead_ids) - 1):
            adjacent_bases.append([base_bead_ids[index], base_bead_ids[index + 1]])
        return adjacent_bases

    @property
    def openmm_topology_chain(self):
        """"""
        return self._topology, self._chain

    def _openmm_topology_chain(self, chain_id=None, update_potential_values=True):
        """"""
        topology = app.Topology()
        chain = topology.addChain(chain_id)
        self._add_residues(topology, chain)
        self._add_bonds(topology)
        if update_potential_values:
            LOGGER.info("updating potentials")
            self.update_potentials()
        return topology, chain

    def _add_residues(self, topology, chain):
        """"""
        for monomer_index, monomer in self.monomers.items():
            residue = self._make_residue(monomer, topology, chain)

    def _make_residue(self, monomer, topology, chain):
        """"""
        residue = topology.addResidue(monomer.residue, chain, id=monomer.monomer_id)
        for bead in monomer.beads:
            self._make_atom(bead, residue, topology)

    def _make_atom(self, bead, residue, topology):
        """"""
        name = bead.element
        try:
            element = threebpnffgenerator.app.Element.getBySymbol(name)
        except KeyError as keyerr:
            threebpnffgenerator.update_openmm_element_definitions()
            element = threebpnffgenerator.app.Element.getBySymbol(name)
        topology.addAtom(name, element, residue, id=bead.id)

    def _add_bonds(self, topology):
        """"""
        for bond in self.bonding_pairs:
            self._make_bond(topology, *bond)

    def _make_bond(self, topology, particle1, particle2):
        """"""
        topology.addBond(particle1, particle2)

    def update_potentials(self):
        """"""
        LOGGER.info("updating bonding potential")
        if (
            "BONDING" in self.potentials.keys()
            or "3BPNBONDING" in self.potentials.keys()
        ):
            self._update_bond_potential()
        if (
            "ANGULAR" in self.potentials.keys()
            or "3BPNANGULAR" in self.potentials.keys()
        ):
            self._update_angle_potential()
        if (
            "NONBONDED" in self.potentials.keys()
            or "1BPANONBONDED" in self.potentials.keys()
        ):
            self._update_nonbonded_potential()
        else:
            if (
                "COULOMB" in self.potentials.keys()
                or "3BPNCOULOMB" in self.potentials.keys()
            ):
                self._update_coulomb_potential()
            if (
                "DISPERSION" in self.potentials.keys()
                or "3BPNDISPERSION" in self.potentials.keys()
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
            else self.potentials["3BPNANGULAR"]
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
            else self.potentials["3BPNBONDING"]
        )
        for bonding_pair in self.bonding_pairs:
            bonding_potential.add_force(
                beads_by_id[bonding_pair[0]], beads_by_id[bonding_pair[1]]
            )

    def _update_nonbonded_potential(self):
        """"""
        beads_by_id = self.beads
        potential = (
            self.potentials["NONBONDED"]
            if "NONBONDED" in self.potentials.keys()
            else self.potentials["1BPANONBONDED"]
        )
        if isinstance(potential, openmmapi.OpenmmNonBondedPotential):
            for bead_id in sorted(beads_by_id.keys()):
                potential.add_force(beads_by_id[bead_id])

    def _update_coulomb_potential(self):
        """"""
        beads_by_id = self.beads
        potential = (
            self.potentials["COULOMB"]
            if "COULOMB" in self.potentials.keys()
            else self.potentials["3BPNCOULOMB"]
        )
        for bead_id in sorted(beads_by_id.keys()):
            potential.add_force(beads_by_id[bead_id])

    def _update_dispersion_potential(self):
        """"""
        beads_by_id = self.beads
        potential = (
            self.potentials["DISPERSION"]
            if "DISPERSION" in self.potentials.keys()
            else self.potentials["3BPNDISPERSION"]
        )
        LOGGER.info("Adding dispersionforce terms for %s", self.name)
        LOGGER.info(
            "Existing parameters: %d", potential.openmm_potential.getNumParticles()
        )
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
            or "1BPANONBONDED" in self.potentials.keys()
        ):
            non_bonded_potential = (
                self.potentials["NONBONDED"]
                if "NONBONDED" in self.potentials.keys()
                else self.potentials["1BPANONBONDED"]
            )
            if not isinstance(non_bonded_potential, openmmapi.OpenmmNonBondedPotential):
                non_bonded_potential = None
        else:
            if (
                "COULOMB" in self.potentials.keys()
                or "1BPACOULOMB" in self.potentials.keys()
            ):
                coulomb_potential = (
                    self.potentials["COULOMB"]
                    if "COULOMB" in self.potentials.keys()
                    else self.potentials["1BPACOULOMB"]
                )
            if (
                "DISPERSION" in self.potentials.keys()
                or "1BPADISPERSION" in self.potentials.keys()
            ):
                dispersion_potential = (
                    self.potentials["DISPERSION"]
                    if "DISPERSION" in self.potentials.keys()
                    else self.potentials["1BPADISPERSION"]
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
        # for dihedral_quartet in  self.dihedral_quartets:
        #     if coulomb_potential is not None:
        #         coulomb_potential.add_exclusion(beads_by_id[dihedral_quartet[0]], beads_by_id[dihedral_quartet[-1]])
        #     if dispersion_potential is not None:
        #         dispersion_potential.add_exclusion(beads_by_id[dihedral_quartet[0]], beads_by_id[dihedral_quartet[-1]])

    @property
    def openmm_chain_positions(self):
        """"""
        ordered_positions = []
        for monomer_id in sorted(self.monomers.keys()):
            ordered_positions.extend(
                self.monomers[monomer_id].ordered_positions_as_quantities
            )
        return ordered_positions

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
        monomer_length = (
            threebpndata.EQUILIBRIUM_BOND_LENGTHS["RP3"]
            + threebpndata.EQUILIBRIUM_BOND_LENGTHS["P5R"]
        ).in_units_of(unit.angstrom)

        molecule_length = len(self.monomers) * monomer_length
        return molecule_length._value

    def aromatic_residues(self):
        """"""
        aromatic_residues = []
        for index, bead in self.beads.items():
            if bead.name in ["NA", "NG", "NC", "NU"]:
                aromatic_residues.append(index)
        return aromatic_residues

    def _chain_residues(self):
        """"""
        chain_residues = []
        for index, bead in self.beads.items():
            if bead.name not in ["NA", "NG", "NC", "NU"]:
                chain_residues.append(index)
        return chain_residues

    def translate(self, translation_vector):
        """"""
        translated_monomers = {
            monomer_id: monomer.translate(translation_vector)
            for monomer_id, monomer in self.monomers.items()
        }
        return ThreeBPNNucleicAcid(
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
        return ThreeBPNNucleicAcid(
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

        for position, old_monomer_id in enumerate(sorted(self.monomers.keys())):
            new_monomer_id = monomer_id_start + position
            monomer_bead_id_start = bead_id_start + 3 * position
            LOGGER.info(
                "new monomer id: %d new bead start: %d", new_monomer_id, bead_id_start
            )
            new_monomers[new_monomer_id] = self.monomers[old_monomer_id].create_copy(
                new_monomer_id, chain_id, monomer_bead_id_start
            )
        phosphate_start = (
            False if len(new_monomers[monomer_id_start].beads) == 2 else True
        )
        new_bondmap = generate_threespn_na_bondmap(
            len(self.monomers), index_start=bead_id_start, phosphate_start=True
        )
        LOGGER.info("new bondmap: %s", new_bondmap.bondmap.adj)

        return ThreeBPNNucleicAcid(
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

    def to_itp(self, name, nrexcl=2):
        """"""
        if "NONBONDED" in self.potentials.keys():
            if self.potentials["NONBONDED"]._onebpa:
                nrexcl = 3
        if self.bead_index_range["start"] == 0:
            monomer_itp_block = self.monomers_to_itp()
            bond_itp_block = self.bonds_to_itp()
            angle_itp_block = self.angles_to_itp()
            base_stacking_itp_block = self.base_stacking_to_itp()
            base_stacking_exclusions_itp_block = self.base_stacking_exclusions_to_itp()
            itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name:s}	    {nrexcl:d}

[ atoms ]
; nr type resnr residue atom cgnr
{monomer_itp_block:s}

[ bonds ]
; i  j funct   c0       c1
{bond_itp_block:s}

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
            "3BPNBONDING" if "3BPNBONDING" in self.potentials else "BONDING"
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
            "3BPNANGULAR" if "3BPNANGULAR" in self.potentials.keys() else "ANGULAR"
        )
        return self.potentials[angle_potential_key].to_itp(
            particle1, particle2, particle3
        )

    def base_stacking_to_itp(self):
        """"""
        nonbonded_lines = [
            self._base_stacking_to_itp(base_indices)
            for base_indices in self.adjacent_bases
        ]
        return "\n".join(nonbonded_lines)

    def _base_stacking_to_itp(self, base_indices):
        """"""
        return self.potentials["NONBONDED"].base_stacking_pairs_to_itp(base_indices)

    def base_stacking_exclusions_to_itp(self):
        """"""
        exclusion_lines = [
            self._base_stacking_exclusions_to_itp(base_indices)
            for base_indices in self.adjacent_bases
        ]
        return "\n".join(exclusion_lines)

    def _base_stacking_exclusions_to_itp(self, base_indices):
        """"""
        return self.potentials["NONBONDED"].base_stacking_exclusions_to_itp(
            base_indices
        )

    def to_ndx(self, chain_name="MOLECULE", nucleotide_catpi=True, **kwargs):
        """"""
        ndx_contents = {}

        ndx_contents[chain_name] = [str(bead + 1) for bead in self.beads.keys()]
        # ndx_contents += "\n[{}]\n".format(chain_name)
        ndx_contents["CHAIN"] = [str(bead + 1) for bead in self._chain_residues()]
        # ndx_contents += textwrap.fill("\t".join(indices)) +"\n"
        if nucleotide_catpi:
            ndx_contents["FYW"] = [str(bead + 1) for bead in self.aromatic_residues()]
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
