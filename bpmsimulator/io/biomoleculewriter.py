# -*- coding: utf-8 -*-
"""
Biommolecule file wirters.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import textwrap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def write_pdb_file(molecule_list, filename, title="CHAIN", model=1):
    """"""

    pdb_contents = """TITLE     {:s}
MODEL        {:d}
""".format(
        title,
        model,
    )
    for molecule in molecule_list:
        pdb_contents += molecule.to_pdb()
    pdb_contents += "ENDMDL\n"
    with open(filename, "w") as out_file:
        out_file.write(pdb_contents)
    return 0


def write_itp_file(polymer, filename):
    """"""
    itp_contents = polymer.to_itp(name=polymer.name)
    with open(filename, "w") as out_file:
        out_file.write(itp_contents)
    return 0


def write_ndx_file(ndx_dict, filename):
    """"""
    ndx_contents = ""
    for group_name, indices in ndx_dict.items():
        ndx_contents += "\n[{}]\n".format(group_name)
        ndx_contents += textwrap.fill("\t".join(indices)) + "\n"
    with open(filename, "w") as out_file:
        out_file.write(ndx_contents)
    return 0
