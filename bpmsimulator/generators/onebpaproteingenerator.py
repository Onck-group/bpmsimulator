# -*- coding: utf-8 -*-
"""
Factory methods for generating 1BPA protein descriptions from different sources.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import io
import bpmsimulator.io.proteinreader as proteinreader
import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.generators.bondmapgenerator import generate_onebpa_protein_bondmap
from bpmsimulator.classes.molecule.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.molecule.onebpacationpiprotein import OneBPACationPiProtein
from bpmsimulator.classes.molecule.foldedonebpacationpiprotein import FoldedOneBPACationPiProtein
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.utils import coarsegrainer
from bpmsimulator.io import atomicpdbreader
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import (
    OnebpaAnglePotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import (
    OnebpaDihedralPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import (
    OnebpaNonbondedPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpanonbondedcationpipotential import (
    OnebpaNonbondedCationPiPotential,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_potentials(**kwargs):
    """"""
    potentials = {
        "1BPABONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
        "1BPAANGULAR": OnebpaAnglePotential(),
        "1BPADIHEDRAL": OnebpaDihedralPotential(),
    }
    protein_type = kwargs.get("protein_type")
    if protein_type == "1BPAcatpi":
        nonbonded_potential = OnebpaNonbondedCationPiPotential(
            kwargs.get("ion_concentration", 150),
            kwargs.get("temperature", 300),
            hydrophobicities=kwargs.get("hydrophobicities"),
            charges=kwargs.get("charges"),
            repulsions=kwargs.get("repulsions"),
            alpha=kwargs.get("alpha"),
            hydrophobic_strength=kwargs.get("hydrophobic_strength"),
            electrostatic_pairs=kwargs.get("electrostatic_pairs", False),
            electrostatic_interactions=kwargs.get("electrostatic_interactions"),
            nonbonded_pairs=kwargs.get("nonbonded_pairs", False),
            nonbonded_interactions=kwargs.get("nonbonded_interactions"),
            catpi=kwargs.get("catpi"),
            r_catpi=kwargs.get("r_catpi"),
        )
    else:
        nonbonded_potential = OnebpaNonbondedPotential(
            kwargs.get("ion_concentration", 150),
            kwargs.get("temperature", 300),
            hydrophobicities=kwargs.get("hydrophobicities"),
            charges=kwargs.get("charges"),
            repulsions=kwargs.get("repulsions"),
            alpha=kwargs.get("alpha"),
            hydrophobic_strength=kwargs.get("hydrophobic_strength"),
            electrostatic_pairs=kwargs.get("electrostatic_pairs", False),
            electrostatic_interactions=kwargs.get("electrostatic_interactions"),
            nonbonded_pairs=kwargs.get("nonbonded_pairs", False),
            nonbonded_interactions=kwargs.get("nonbonded_interactions"),
        )
    potentials.update({"NONBONDED": nonbonded_potential})
    return potentials


DEFAULT_POTENTIALS_FOR_GROM = create_potentials(protein_type="1BPA")

DEFAULT_POTENTIALS_FOR_GROM_CATIONPI = create_potentials(protein_type="1BPAcatpi")


def generate_protein_from_cg_pdb():
    """"""


def generate_protein_from_all_atom_pdb(
        name,
        potentials,
        atomic_pdb_file_name,
        cgna_type="1BPAcatpi",
        index_start=0,
        constraint_distance=1.0,
    ):
        """This is essentially the same as generate_protein_from_atomic_structure
        only the pdb input is the filename rather than its contents for easy
        of use."""

        atomic_data = atomicpdbreader.parse_atomic_pdb_file(
            atomic_pdb_file_name,
            molecule_type="protein"
        )
        base_list = atomic_data.residues.resnames.tolist()
        positions = coarsegrainer.coarse_grain_structure(
            atomic_data,
            model_type="1BPA"
        )

        monomers = create_monomers(
            base_list,
            positions,
            index_start=index_start,
            folded=True
        )

        bondmap = generate_onebpa_protein_bondmap(
            len(monomers), index_start=index_start
        )

        return FoldedOneBPACationPiProtein(
            name,
            monomers=monomers,
            bondmap=bondmap,
            potentials=potentials,
            constraint_distance=constraint_distance,
        )

def generate_protein_from_json_block(
    molecule_json,
    potentials,
    position_generator=coordgen.generate_bead_coil,
    index_start=0,
    protein_type="1BPA",
    **kwargs,
):
    """

    Parameters
    ----------
    molecule_json : TYPE
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    position_generator : TYPE, optional
        DESCRIPTION. The default is coordgen.generate_bead_coil.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.
    protein_type : TYPE, optional
        DESCRIPTION. The default is "1BPA".

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    # add logic here when extending JSON functionality to determine how to generate protein.
    name = molecule_json["mol_name"]
    if "sequence" in molecule_json.keys():
        residue_list = molecule_json["sequence"]
        LOGGER.info(f"protein type: {protein_type}")
        return generate_protein_from_residue_information(
            name,
            residue_list,
            potentials,
            position_generator=position_generator,
            index_start=index_start,
            protein_type=protein_type,
        )
    elif "pdb_type" in molecule_json.keys():
        if molecule_json.get("pdb_type") == "atomic":
            atomic_pdb_contents = molecule_json["pdb_contents"]
            return generate_protein_from_atomic_structure(
                name,
                potentials,
                atomic_pdb_contents)


def generate_protein_from_residue_list_file(
    filename,
    potentials,
    position_generator=coordgen.generate_bead_coil,
    index_start=0,
    protein_type="1BPA",
):
    """"""
    LOGGER.debug(f"protein_type: {protein_type}")

    name, residue_list = proteinreader.read_residue_list_file(filename)
    return generate_protein_from_residue_information(
        name,
        residue_list,
        potentials,
        position_generator=position_generator,
        index_start=index_start,
        protein_type=protein_type,
    )


def generate_protein_from_atomic_structure(
    name,
    potentials,
    atomic_pdb_contents,
    cgna_type="1BPAcatpi",
    index_start=0,
    constraint_distance=1.0,
):
    """"""

    atomic_data = atomicpdbreader.parse_atomic_pdb_file(
        io.StringIO(atomic_pdb_contents),
        molecule_type="protein"
    )
    base_list = atomic_data.residues.resnames.tolist()
    positions = coarsegrainer.coarse_grain_structure(
        atomic_data,
        model_type="1BPA"
    )

    monomers = create_monomers(
        base_list,
        positions,
        index_start=index_start,
        folded=True
    )

    bondmap = generate_onebpa_protein_bondmap(
        len(monomers), index_start=index_start
    )

    return FoldedOneBPACationPiProtein(
        name,
        monomers=monomers,
        bondmap=bondmap,
        potentials=potentials,
        constraint_distance=constraint_distance,
    )


def generate_protein_from_residue_information(
    name,
    residue_list,
    potentials,
    position_generator=coordgen.generate_bead_coil,
    index_start=0,
    protein_type="1BPA",
):
    """"""

    if protein_type == "1BPA":
        return generate_protein_from_residue_list(
            name, residue_list, potentials, position_generator, index_start=index_start
        )
    elif protein_type == "1BPAcatpi":
        LOGGER.debug("Creating 1BPAcatpi molecule")
        return generate_cationpi_protein_from_residue_list(
            name, residue_list, potentials, position_generator, index_start=index_start
        )


def generate_cationpi_protein_from_residue_list(
    name, residue_list, potentials, position_generator, index_start=0
):
    """Generate 1BPA-cationpi protein from residue sequence.

    Parameters
    ----------
    name : TYPE
        DESCRIPTION.
    residue_list : TYPE
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    position_generator : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    coordinates = position_generator(len(residue_list))
    monomers = create_monomers(residue_list, coordinates, index_start=index_start)
    bondmap = generate_onebpa_protein_bondmap(len(monomers), index_start=index_start)
    return OneBPACationPiProtein(name, monomers, bondmap, potentials=potentials)


def generate_protein_from_residue_list(
    name, residue_list, potentials, position_generator, index_start=0
):
    """Generate 1BPA protein from residue sequence.

    Parameters
    ----------
    name : TYPE
        DESCRIPTION.
    residue_list : TYPE
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    position_generator : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    coordinates = position_generator(len(residue_list))
    monomers = create_monomers(residue_list, coordinates, index_start=index_start)
    bondmap = generate_onebpa_protein_bondmap(len(monomers), index_start=index_start)
    return OnebpaProtein(name, monomers, bondmap, potentials=potentials)


def create_monomers(residue_list, positions, index_start=0, folded=False):
    """

    Parameters
    ----------
    residue_list : TYPE
        DESCRIPTION.
    positions : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    monomers : TYPE
        DESCRIPTION.

    """
    monomers = {}

    for index, residue in enumerate(residue_list, start=index_start):
        monomer = OnebpaMonomer(residue, positions[index-index_start], index, index + 1, folded=folded)
        monomers[monomer.monomer_id] = monomer
    return monomers
