# -*- coding: utf-8 -*-
"""
Coarse graining utils for atomic universes.

:Authors:
    Martijn Feenstra <>
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.io.atomicpdbreader as atomicpdbreader

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)


def coarse_grain_structure(mol_universe, model_type="3BPN"):
    """"""
    # returns CG coordinates
    cg_positions = []
    for residue in mol_universe.residues:
        # perform task
        monomer_positions = coarse_grain_residue(residue, model_type)
        cg_positions.append(monomer_positions)

    return cg_positions


def coarse_grain_residue(residue, model_type):
    """"""
    # CG single residue
    if model_type == "3BPN":
        return coarse_grain_3bpn_residue(residue)
    elif model_type == "1BPA":
        return coarse_grain_1bpa_residue(residue)


def coarse_grain_1bpa_residue(residue):
    """"""
    return residue.atoms.select_atoms("name CA").center_of_mass()


def coarse_grain_3bpn_residue(residue):
    """"""
    # return array of coordinates
    phosphate_residue = coarse_grain_phosphate(residue)
    LOGGER.debug(f"Phosphate residue: {phosphate_residue}")
    if phosphate_residue is not None:
        return [
            coarse_grain_phosphate(residue),
            coarse_grain_ribose(residue),
            coarse_grain_nucleotide(residue),
        ]
    else:
        return [coarse_grain_ribose(residue), coarse_grain_nucleotide(residue)]


def coarse_grain_phosphate(residue):
    """"""
    atom_selection = create_atom_selection(
        atomicpdbreader.ATOM_GROUPS["Nphosphate"], residue.resid
    )
    center_of_mass = residue.atoms.select_atoms(atom_selection).center_of_mass()
    if len(center_of_mass) == 3:
        return center_of_mass
    return None


def coarse_grain_ribose(residue):
    """"""
    atom_selection = create_atom_selection(
        atomicpdbreader.ATOM_GROUPS["Nribose"], residue.resid
    )
    return residue.atoms.select_atoms(atom_selection).center_of_mass()


def coarse_grain_nucleotide(residue):
    """"""
    try:
        atom_group = atomicpdbreader.ATOM_GROUPS[
            atomicpdbreader.RESNAME_NUCLEOTIDE_MAP[residue.resname]
        ]
        atom_selection = create_atom_selection(atom_group, residue.resid)
        return residue.atoms.select_atoms(atom_selection).center_of_mass()
    except KeyError:
        LOGGER.error(f"{residue.name} is not recognised. Aborting mapping.")
        raise ValueError(f"Unrecognised residue detected: {residue.name}")


def create_atom_selection(atom_collection, residue_resid):
    """"""
    formatted_names = [f"name {atom}" for atom in sorted(atom_collection)]
    atom_selection = " or ".join(formatted_names)
    return atom_selection  # f"resid {residue_resid} and ({atom_selection})"
