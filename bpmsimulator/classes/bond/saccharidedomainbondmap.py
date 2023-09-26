# -*- coding: utf-8 -*-
"""
Bond map class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import networkx as nx
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class SaccharideDomainBondMap(DomainBondMap):
    """"""