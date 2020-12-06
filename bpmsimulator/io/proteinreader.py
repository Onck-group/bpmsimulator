# -*- coding: utf-8 -*-
"""
Methods to read in protein descriptions.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.information.aainformation as bpminf

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)



def parse_all_atom_pdb(filename):
    """
    
    TODO- read all atom/heavy atom pdb to biomolecule and then process to generate CG version with factory.

    Parameters
    ----------
    filename : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    
    
def parse_cg_pdb(filename, cg_method):
    """
    
    TODO- read in existing CG pdb structure for conversion to other description/
    generate itp file.

    Parameters
    ----------
    filename : TYPE
        DESCRIPTION.
    cg_method : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """

    
def read_residue_list_file(filename):
    """Read residue list information from a simple text file.
    
    Protein name is on the first line after a '%' character. Single letter codes
    are used to represent each amino acid present in the protein.
    
    Standard convention should be assumed- First residue should be the N terminus
    end of protein.

    Parameters
    ----------
    filename : str
        filename.

    Returns
    -------
    protein_name : str
        Protein name.
    residue_sequence : list
        List of three letter residue names, starting from N-terminus.

    """
    filecontents = None
    with open(filename, "r") as protein_file:
        file_contents = protein_file.readlines()
        filecontents = [line for line in file_contents]
    protein_name = filecontents[0].strip().replace("%","")
    residue_sequence =  [bpminf.RES_LIB[aa] for aa in filecontents[1].strip()]
    return protein_name, residue_sequence