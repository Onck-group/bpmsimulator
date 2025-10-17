# -*- coding: utf-8 -*-
"""
Bond class.

:Authors:
    Mark Driver <mdd31>
"""

from bpmsimulator.utils.pdbutils import hybrid36_serial
import logging

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class Bond(object):
    """"""

    @classmethod
    def to_pdb_conect(self, particle1, particle2):
        """"""
        return "{:6s}{:>5s}{:>5s}".format(
            "CONECT",
            hybrid36_serial(particle1.id + 1, 5),
            hybrid36_serial(particle2.id + 1, 5),
        )
