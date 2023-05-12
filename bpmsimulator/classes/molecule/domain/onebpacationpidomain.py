# -*- coding: utf-8 -*-
"""
1BPA cation pi Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
from bpmsimulator.generators.bondmapgenerator import generate_onebpa_protein_bondmap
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
from bpmsimulator.classes.molecule.domain.onebpadomain import OnebpaDomain
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS = {
    "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
    "ANGULAR": OnebpaAnglePotential(),
    "DIHEDRAL": OnebpaDihedralPotential(),
    "NONBONDED": OnebpaNonbondedCationPiPotential(150.0, 300),
}


class OnebpaCationPiDomain(OnebpaDomain):
    """1BPA cation pi protein.

    Overload methods of a standard 1BPA protein to include required information
    for the specific cation-aromatic pi system interactions.

    """

    def __repr__(self):
        """"""
        return f"""OnebpaCationpiDomain({self.name}, moonomers={self.monomers}, bondmap={self.bondmap},
                 potentials=self.potentials,
                 chain_id={self._chain_id}, molecule_id={self.molecule_id})"""

    def cation_residues(self):
        """"""
        cation_residues = []
        for index, bead in self.beads.items():
            if bead.name in ["LYS", "ARG"]:
                cation_residues.append(index)

        return cation_residues

    def aromatic_residues(self):
        """"""
        aromatic_residues = []
        for index, bead in self.beads.items():
            if bead.name in ["PHE", "TYR", "TRP"]:
                aromatic_residues.append(index)
        return aromatic_residues

    def _chain_residues(self):
        """"""
        chain_residues = []
        for index, bead in self.beads.items():
            if bead.name not in ["LYS", "ARG", "PHE", "TYR", "TRP"]:
                chain_residues.append(index)
        return chain_residues

    def update_potentials(self):
        """"""
        LOGGER.info("updating bonding potential")
        if (
            "BONDING" in self.potentials.keys()
            or "1BPABONDING" in self.potentials.keys()
        ):
            self._update_bond_potential()
        if (
            "ANGULAR" in self.potentials.keys()
            or "1BPAANGULAR" in self.potentials.keys()
        ):
            self._update_angle_potential()
        if (
            "DIHEDRAL" in self.potentials.keys()
            or "1BPADIHEDRAL" in self.potentials.keys()
        ):
            self._update_dihedral_potential()
        if (
            "NONBONDED" in self.potentials.keys()
            or "1BPANONBONDED" in self.potentials.keys()
        ):
            self._update_nonbonded_potential()
        else:
            if (
                "COULOMB" in self.potentials.keys()
                or "1BPACOULOMB" in self.potentials.keys()
            ):
                self._update_coulomb_potential()
            if (
                "DISPERSION" in self.potentials.keys()
                or "1BPADISPERSION" in self.potentials.keys()
            ):
                self._update_dispersion_potential()
            if (
                "CATIONPI" in self.potentials.keys()
                or "1BPACATIONPI" in self.potentials.keys()
            ):
                self._update_cationpi_potential()

        LOGGER.info("updating exclusions")
        self._update_exclusions()
        LOGGER.info("updating additional cation pi exclusions")
        self._update_cationpi_exclusions()

    def _update_cationpi_potential(self):
        """"""
        beads_by_id = self.beads
        potential = (
            self.potentials["CATIONPI"]
            if "CATIONPI" in self.potentials.keys()
            else self.potentials["CATIONPI"]
        )
        LOGGER.info("Adding cation-pi force terms for %s", self.name)
        LOGGER.info(
            "Existing parameters: %d", potential.openmm_potential.getNumParticles()
        )
        for bead_id in self.cation_residues():
            potential.add_force(beads_by_id[bead_id])
        for bead_id in self.aromatic_residues():
            potential.add_force(beads_by_id[bead_id])

    def _update_cationpi_exclusions(self):
        """"""
        beads_by_id = self.beads
        coulomb_potential = None
        dispersion_potential = None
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

        for cation_residue in self.cation_residues():
            for aromatic_residue in self.aromatic_residues():
                if coulomb_potential is not None:
                    coulomb_potential.add_exclusion(
                        beads_by_id[cation_residue], beads_by_id[aromatic_residue]
                    )
                if dispersion_potential is not None:
                    dispersion_potential.add_exclusion(
                        beads_by_id[cation_residue], beads_by_id[aromatic_residue]
                    )

    def translate(self, translation_vector):
        """"""
        translated_monomers = {
            monomer_id: monomer.translate(translation_vector)
            for monomer_id, monomer in self.monomers.items()
        }
        return OnebpaCationPiDomain(
            self.name,
            monomers=translated_monomers,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
        )

    def rotate(self, rotation_matrix):
        """"""
        rotated_monomers = {
            monomer_id: monomer.rotate(rotation_matrix)
            for monomer_id, monomer in self.monomers.items()
        }
        return OnebpaCationPiDomain(
            self.name,
            monomers=rotated_monomers,
            bondmap=self.bondmap,
            potentials=self.potentials,
            update_potential_values=False,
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
        return OnebpaCationPiDomain(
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

    def to_ndx(self, chain_name="MOLECULE", is_system=True, **kwargs):
        """"""
        ndx_contents = {}

        ndx_contents[chain_name] = [str(bead + 1) for bead in self.beads.keys()]

        ndx_contents["CHAIN"] = [str(bead + 1) for bead in self._chain_residues()]

        ndx_contents["RK"] = [str(bead + 1) for bead in self.cation_residues()]

        ndx_contents["FYW"] = [str(bead + 1) for bead in self.aromatic_residues()]

        return ndx_contents
