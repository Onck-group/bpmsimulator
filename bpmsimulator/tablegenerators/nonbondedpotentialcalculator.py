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
    return np.arange(0, 3001 * 0.002, 0.002)


# FUNCTIONS FOR ALI-8-6


def g_ali(r, sigma):
    if r < 0.3:
        return (0.3 * dg_ali(r, sigma) + g_ali(0.3, sigma)) - dg_ali(
            r, sigma
        ) * r  # Linear function with slope of g(0.3)
    elif r < sigma:
        return -(4.0 / 3.0) * (sigma / r) ** 6 + (1.0 / 3.0)
    else:
        return -((sigma / r) ** 8)


def dg_ali(r, sigma):
    if r < 0.3:
        return dg_ali(0.3, sigma)  # = Slope of g(0.3) = dg(0.3)
    elif r < sigma:
        return -(8 * sigma**6) / (r**7)
    else:
        return -(8 * sigma**8) / (r**9)


def h_ali(r, sigma):
    if r < 0.3:
        return (0.3 * dh_ali(r, sigma) + h_ali(0.3, sigma)) - dh_ali(
            r, sigma
        ) * r  # Linear function with slope of h(0.3)
    else:
        return (sigma / r) ** 8


def dh_ali(r, sigma):
    if r < 0.3:
        return (8 * sigma**8) / (0.3**9)  # = Slope of h(0.3) = dh(0.3)
    else:
        return (8 * sigma**8) / (r**9)
