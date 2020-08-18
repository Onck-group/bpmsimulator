# -*- coding: utf-8 -*-
"""
1BPA monomer class.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from biomoleculemaker.classes.abstract.monomer import Monomer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaMonomer(Monomer):
    """"""
    
    def __init__(self, residue_name, position,):
        """

        Parameters
        ----------
        residue_name : TYPE
            DESCRIPTION.
        position : TYPE
            DESCRIPTION.

        Returns
        -------
        TYPE
            DESCRIPTION.

        """
        self._residue = residue_name
                