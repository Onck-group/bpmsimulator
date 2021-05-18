# -*- coding: utf-8 -*-
"""
Calculate non-bonded potentials for different functional forms.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

def r_coords():
    """Generate r coordinate array for tabulated non-bonded potentials.
    
    This creates an r coordinate every 0.002nm between 0.0 and 6.0nm.

    Returns
    -------
    list
        array of r coordinates.

    """
    return np.arange(0, 3001*0.002, 0.002)