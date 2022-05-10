# -*- coding: utf-8 -*-
"""
Coarse graining utils for atomic universes.

:Authors:
    Martijn Feenstra <>
"""

import logging
import numpy as np
import bpmsimulator.io.atomicpdbreader as atomicpdbreader
import MDAnalysis

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


ATOM_GROUPS = {
    "Nphosphate": {'OP1','OP2','P'},
    "Nribose": {"C1'", "C2'", "C3'", "C4'", "C5'", "O2'", "O3'", "O4'", "O5'"},            
    "NG" : {'C2', 'C4', 'C5', 'C6', 'C8', 'N1', 'N2', 'N3', 'N7', 'N9', 'O6'},
    "NA" : {'C2', 'C4', 'C5', 'C6', 'C8', 'N1', 'N3', 'N6', 'N7', 'N9'},
    "NC" : {'C2', 'C4', 'C5', 'C6', 'N1', 'N3', 'N4', 'O2'},
    "NU" : {'C2', 'C4', 'C5', 'C6', 'N1', 'N3', 'O2', 'O4'},
    }



def coarse_grain_structure(mol_universe, model_type="3BPN"):
    ""
    #returns CG coordinates
    cg_positions = []
    for residue in mol_universe.residues:
        #perform task
        monomer_positions = coarse_grain_residue(residue, model_type)
        cg_positions.append(monomer_positions)

    return cg_positions


def coarse_grain_residue(residue, model_type):
    ""
    #CG single residue
    if model_type == "3BPN":
        return coarse_grain_3bpn_residue(residue)
    
def coarse_grain_3bpn_residue(residue):
    ""
    #return array of coordinates
    if residue.resid == 1:
        return [
            coarse_grain_ribose(residue),
            coarse_grain_nucleotide(residue)
            ]
    else:
        return [
            coarse_grain_phosphate(residue),
            coarse_grain_ribose(residue),
            coarse_grain_nucleotide(residue)
            ]
    
def coarse_grain_phosphate(residue):
    ""
    atom_selection = create_atom_selection(ATOM_GROUPS["Nphosphate"], residue.resid)
    return residue.atoms.select_atoms(atom_selection).center_of_mass()
    
    
def coarse_grain_ribose(residue):
    ""
    atom_selection = create_atom_selection(ATOM_GROUPS["Nribose"], residue.resid)
    return residue.atoms.select_atoms(atom_selection).center_of_mass()
    
def coarse_grain_nucleotide(residue):
    ""
    resname = residue.resname
    if resname == "G":
        atom_selection = create_atom_selection(ATOM_GROUPS["NG"], residue.resid)
        return residue.atoms.select_atoms(atom_selection).center_of_mass()
    
    
    elif resname == "C":
        atom_selection = create_atom_selection(ATOM_GROUPS["NC"], residue.resid)
        return residue.atoms.select_atoms(atom_selection).center_of_mass()
    
    elif resname == "A":
        atom_selection = create_atom_selection(ATOM_GROUPS["NA"], residue.resid)
        return residue.atoms.select_atoms(atom_selection).center_of_mass()
    
    elif resname == "U":
        atom_selection = create_atom_selection(ATOM_GROUPS["NU"], residue.resid)
        return residue.atoms.select_atoms(atom_selection).center_of_mass()
    
    else:
        return None 
    
def create_atom_selection(atom_collection, residue_resid):
    ""
    formatted_names = [f"name {atom}" for atom in sorted(atom_collection) ]
    atom_selection = " or ".join(formatted_names)
    return atom_selection #f"resid {residue_resid} and ({atom_selection})"
    
    