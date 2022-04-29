# -*- coding: utf-8 -*-
"""
Atomic PDB file reader.

:Authors:
    Martijn Feenstra <>
"""

import logging
import MDAnalysis

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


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
    universe : TYPE
        DESCRIPTION.

    """
    
    universe = MDAnalysis.Universe(pdb_filename)
    #TODO Checks
    if check_structure(universe, **kwargs):
        return universe
    else:
        raise ValueError(f"Incomplete structure: {pdb_filename}")

def check_structure(universe, **kwargs):
    ""
    """
    if good: return True
else: return False
    """