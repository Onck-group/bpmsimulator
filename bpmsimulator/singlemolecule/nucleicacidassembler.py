# -*- coding: utf-8 -*-
"""
1BPA protein system assembler for running calculations on a single protein.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.generators.nucleicacidgenerator as nucleicacidgenerator
from bpmsimulator.generators.nucleicacidgenerator import (
    generate_nucleic_acid_from_json_block,
)
from bpmsimulator.generators.nucleicacidgenerator import (
    DEFAULT_POTENTIALS_FOR_GROM_3BPN,
)
from bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem
import bpmsimulator.generators.coordinategenerator as coordgen
import bpmsimulator.io.biomoleculewriter as biowriter


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def get_coordgen_method(**kwargs):
    """"""
    coordgen_type = kwargs.get("coordgen", "helix")
    if coordgen_type == "ladder":
        return coordgen.generate_nucleic_acid_bead_chain
    elif coordgen_type == "box":
        return coordgen.generate_nucleic_acid_bead_box
    else:
        return coordgen.generate_nucleic_acid_bead_helix
