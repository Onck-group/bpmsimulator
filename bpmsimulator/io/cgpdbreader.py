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

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)



def parse_cg_pdb_file(pdb_filename, **kwargs):
    ""
    universe = read_cg_pdb_file(pdb_filename, **kwargs)
    domain_data = kwargs.get("domain_data", {})
    domains = {}
    for domain_name, domain_range in domain_data.items():
        domains[domain_name] = create_domain_monomers(universe, segid=domain_range["segid"],
                                                      domain_start=domain_range["start"],
                                                      domain_end=domain_range["end"])
    return domains

def create_domain_monomers(universe, **kwargs):
    ""
    atom_selection = universe.select_atoms(create_residue_selection(**kwargs))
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
    if kwargs.get("domain_type", "protein"):
        return create_protein_monmer(residue, **kwargs)
        
def create_protein_monmer(residue, **kwargs):
    ""
    #Assumption we have a 1BPA protein
    residue_name = residue.resname
    position = residue.atoms.positions[0]
    monomer_id = residue.resindex
    residue_number = residue.resid
    chain_id = residue.segid
    is_folded = True if len(residue.atoms.names[0])==2 else False
    return OnebpaMonomer(residue_name, position, monomer_id, residue_number,
                         chain_id=chain_id, folded=is_folded)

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