# -*- coding: utf-8 -*-
"""
Methods to read in nucleic acid descriptions.

:Authors:
    Mark Driver <mdd31>
"""

import logging


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def read_base_residue_file(
    filename,
):
    """"""
    filecontents = None
    with open(filename, "r") as protein_file:
        file_contents = protein_file.readlines()
        filecontents = [line for line in file_contents]
    strandname = filecontents[0].strip().replace("%", "")
    base_sequence = [base_code for base_code in file_contents[1].strip()]
    return strandname, base_sequence
