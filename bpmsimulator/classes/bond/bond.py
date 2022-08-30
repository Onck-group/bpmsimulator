# -*- coding: utf-8 -*-
"""
Bond abstract class.

:Authors:
    Mark Driver <mdd31>
"""


import logging

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class Bond(object):
    """"""

    @classmethod
    def to_pdb_conect(self, particle1, particle2):
        """"""
        return "{:6s}{:5d}{:5d}".format("CONECT", particle1.id + 1, particle2.id + 1)
