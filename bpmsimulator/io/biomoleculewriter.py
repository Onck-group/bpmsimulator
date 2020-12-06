# -*- coding: utf-8 -*-
"""
Biommolecule file wirters.

:Authors:
    Mark Driver <mdd31>
"""

import logging

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

def write_pdb_file(polymer, filename):
    ""
    pdb_contents = polymer.to_pdb()
    with open(filename, "w") as out_file:
        out_file.write(pdb_contents)
    return 0

def write_itp_file(polymer, filename):
    ""
    itp_contents = polymer.to_itp( name=polymer.name)
    with open(filename, "w") as out_file:
        out_file.write(itp_contents)
    return 0

def write_ndx_file(polymer, filename):
    ""
    ndx_contents = polymer.to_ndx()
    with open(filename, "w") as out_file:
        out_file.write(ndx_contents)
    return 0