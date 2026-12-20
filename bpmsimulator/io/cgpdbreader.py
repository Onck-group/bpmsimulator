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
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonomer
from bpmsimulator.information import onebps_data

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)



def parse_cg_pdb_file(pdb_filename, **kwargs):
    ""
    universe = read_cg_pdb_file(pdb_filename, **kwargs)
    domain_data = kwargs.get("domain_data", {})
    bead_prefix = kwargs.get("bead_prefix", "")
    prefix_residues = kwargs.get("prefix_residues", [])
    domains = {}
    for domain_name, domain_info in domain_data.items():
        domains[domain_name] = create_domain_monomers(
            universe,
            segid=domain_info["segid"],
            domain_start=domain_info["start"],
            domain_end=domain_info["end"],
            domain_type=domain_info.get("domain_type", "protein"),
            bead_prefix=bead_prefix,
            prefix_residues=prefix_residues,
        )
    return domains

def create_domain_monomers(universe, **kwargs):
    ""
    selection_string = create_residue_selection(**kwargs)
    LOGGER.debug(f"{selection_string}")
    atom_selection = universe.select_atoms(selection_string)
    residues = atom_selection.residues
    return create_monomers(residues, **kwargs)
    
    

def create_monomers(residues, **kwargs):
    ""
    monomers = []
    for residue in residues:
        monomers.append(create_monomer(residue, **kwargs))
    return {monomer.monomer_id: monomer for monomer in monomers}

def create_monomer(residue, **kwargs):
    ""
    if kwargs.get("domain_type", "protein") == "protein":
        return create_protein_monmer(residue, **kwargs)
    elif kwargs.get("domain_type", "protein") == "saccharide":
        return create_saccharide_monmer(residue, **kwargs)
        
def create_protein_monmer(residue, **kwargs):
    ""
    #Assumption we have a 1BPA protein
    residue_name = residue.resname
    position = residue.atoms.positions[0]
    monomer_id = residue.resindex
    residue_number = residue.resid
    chain_id = residue.segid
    is_folded = True if len(residue.atoms.names[0])==2 else False
    bead_prefix = kwargs.get("bead_prefix", "")
    prefix_residues = kwargs.get("prefix_residues", [])
    return OnebpaMonomer(
        residue_name, position, monomer_id, residue_number,
        chain_id=chain_id, folded=is_folded,
        bead_prefix=bead_prefix,
        prefix_residues=prefix_residues,
    )

def create_saccharide_monmer(residue, **kwargs):
    ""
    residue_name = onebps_data.Atom_name_dic_to1[residue.atoms[0].name]
    monomer_id = residue.resindex
    residue_number = residue.resid
    chain_id = residue.segid
    positions = residue.atoms.positions
    #from IPython import embed;embed() 
    return OnebpsMonomer.from_position_array(residue_name, positions,
                                             monomer_id,
                                             chain_id=chain_id,
                                             bead_start_index=residue.atoms[0].index)
    
def convert_domain_connections(domain_connections):
    ""
    updated_connections = {}
    for  domain_names, domain_indices in domain_connections.items():
        if isinstance(domain_names, str):
            updated_connections[tuple(domain_names.split("_-_"))] = domain_indices
        else:
            updated_connections[domain_names] = domain_indices
    return updated_connections


def create_residue_selection(
    segid="A",
    domain_start=1,
    domain_end=-1,
    **kwargs,
):
    """"""
    
    return f"segid {segid} and resid {domain_start}:{domain_end}"

def read_cg_pdb_file(pdb_filename, **kwargs):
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
    
    return universe
