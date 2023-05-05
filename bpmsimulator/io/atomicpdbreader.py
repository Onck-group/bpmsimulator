# -*- coding: utf-8 -*-
"""
Atomic PDB file reader.

:Authors:
    Martijn Feenstra <>
    Mark Driver <mdd31>
"""

import logging
import numpy as np
import MDAnalysis
from bpmsimulator.information.aainformation import AA_LIB
from bpmsimulator.information.threebpndata import RESNAME_NUCLEOTIDE_MAP

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

ATOM_GROUPS = {
    "Nphosphate": {"OP1", "OP2", "P"},
    "Nribose": {"C1'", "C2'", "C3'", "C4'", "C5'", "O2'", "O3'", "O4'", "O5'"},
    "NG": {"C2", "C4", "C5", "C6", "C8", "N1", "N2", "N3", "N7", "N9", "O6"},
    "NA": {"C2", "C4", "C5", "C6", "C8", "N1", "N3", "N6", "N7", "N9"},
    "NC": {"C2", "C4", "C5", "C6", "N1", "N3", "N4", "O2"},
    "NU": {"C2", "C4", "C5", "C6", "N1", "N3", "O2", "O4"},
}


def parse_atomic_pdb_file(pdb_filename, **kwargs):
    """

    Parameters
    ----------
    pdb_filename : TYPE
        DESCRIPTION.
    **kwargs : TYPE
        DESCRIPTION.

    Raises
    ------
    ValueError
        DESCRIPTION.

    Returns
    -------
    universe : MDAnalysis.Universe
        DESCRIPTION.

    """

    universe = MDAnalysis.Universe(pdb_filename, format="pdb")
    universe = universe.select_atoms(create_residue_deselection(**kwargs))
    # TODO Checks
    if check_structure(universe, **kwargs):
        return universe
    else:
        raise ValueError(f"Incomplete structure: {pdb_filename}")


def check_structure(universe, **kwargs):
    """Check the input structure.

    Perform checks that all residues are present and that they contain no
    missing heavy atoms (Hydrogens may be missing based on method to resolve
    structure).

    Parameters
    ----------
    universe : MDAnalysis.Universe
        DESCRIPTION.
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    boolean

    """
    molecule_type = kwargs.get("molecule_type", "nucleic_acid")
    if molecule_type == "nucleic_acid":

        return check_nucleic_acid(universe.residues, **kwargs)
    elif molecule_type == "protein":
        return check_protein(universe.residues, **kwargs)

    return False


def check_nucleic_acid(residues, **kwargs):
    """"""
    if not np.all(np.equal(residues.resids, np.arange(1, len(residues) + 1))):
        return False
    LOGGER.info(
        "Residue IDs match expected sequence, moving to check individual residues."
    )
    standard_nucleic_acid_residues = ["G", "C", "U", "A"]
    ptm_nucleic_acid_residues = [
        "1MG",
        "2MG",
        "H2U",
        "M2G",
        "OMC",
        "OMG",
        "PSU",
        "5MC",
        "7MG",
        "5MU",
        "1MA",
    ]
    for residue in residues:

        if residue.resname in standard_nucleic_acid_residues:
            if not check_nucleic_acid_residue(residue, **kwargs):
                return False
        elif residue.resname in ptm_nucleic_acid_residues:
            LOGGER.warning(
                f"Found a non standard residue that we can describe: {residue.resname}"
            )
            if not check_nucleic_acid_residue(residue, **kwargs):
                return False
        else:
            LOGGER.warning(f"Found a non standard residue: {residue.resname}")
            return False
    return True


def check_nucleic_acid_residue(residue, **kwargs):
    """"""
    actual_atom_names = set(residue.atoms.names)
    LOGGER.debug(
        f"Found Nucleic acid: {residue.resname}, ID: {residue.resid} \n atoms: {actual_atom_names}"
    )
    # test ribose
    if not ATOM_GROUPS["Nribose"] < actual_atom_names:
        LOGGER.debug("Ribose group not found")
        return False
    # test phosphate if not res ==1
    if (not ATOM_GROUPS["Nphosphate"] < actual_atom_names) and (residue.resid != 1):
        LOGGER.debug("Phosphate group not found")
        return False
    # test base
    if not ATOM_GROUPS[RESNAME_NUCLEOTIDE_MAP[residue.resname]] < actual_atom_names:
        return False
    return True


def check_protein(residues, **kwargs):
    """"""
    standard_protein_residues = AA_LIB.keys()
    for residue in residues:
        if residue.resname in standard_protein_residues:
            if not check_protein_residue(residue, **kwargs):
                return False
        else:
            LOGGER.warning(f"Found a non standard residue: {residue.resname}")
            return False
    return True


def check_protein_residue(residue, **kwargs):
    """"""

    actual_atom_names = set(residue.atoms.names)
    LOGGER.debug(
        f"""Found Amino acid: {residue.resname}, ID: {residue.resid}
        atoms: {actual_atom_names}"""
    )
    if not {"CA"} < actual_atom_names:
        LOGGER.debug("Alpha carbon not found")
        return False
    return True


def create_residue_deselection(
    segid="A",
    solvent_resnames=["HOH"],
    ion_resnames=["MG", "NA", "K"],
    ligand_resnames=["SPM"],
    **kwargs,
):
    """"""
    residue_deselction = [
        f"not resname {resname}"
        for resname in [*solvent_resnames, *ion_resnames, *ligand_resnames]
    ]
    return f"segid {segid} and " + " and ".join(residue_deselction)
