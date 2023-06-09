# -*- coding: utf-8 -*-
"""
Calculate non-bonded potentials for different functional forms.

:Authors:
    Mark Driver <mdd31>
    Saber Shakibi <sbr-shakibi>
"""

import logging
import numpy as np

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def r_coords(r_cut=5.0):
    """Generate r coordinate array for tabulated non-bonded potentials.

    This creates an r coordinate every 0.002nm between 0.0 and r_cut (nm).

    Returns
    -------
    list
        array of r coordinates.

    """
    r_max=r_cut+1;
    return np.arange(0, r_max + 0.002, 0.002)


# FUNCTIONS FOR ALI-8-6


def g_ali(r, sigma,r0=0.3):
    """
    The parameter r0 is a distance where for r<r0 the potential is linearly extrapolated to avoid
    errors from GROMACS about inf, nan or very large entries for .xvg files.
    This value is typically assumed to be 0.3 for proteins but in 1BPS model, since the value of 
    sigma is close to 0.3 nm this value is reduced to 0.1 nm.
    """
    if r < r0:
        return (r0 * dg_ali(r, sigma,r0=r0) + g_ali(r0, sigma,r0=r0)) - dg_ali(
            r, sigma,r0=r0
        ) * r  # Linear function with slope of g(r0)
    elif r < sigma:
        return -(4.0 / 3.0) * (sigma / r) ** 6 + (1.0 / 3.0)
    else:
        return -((sigma / r) ** 8)


def dg_ali(r, sigma,r0=0.3):
    """
    The parameter r0 is a distance where for r<r0 the potential is linearly extrapolated to avoid
    errors from GROMACS about inf, nan or very large entries for .xvg files.
    This value is typically assumed to be 0.3 for proteins but in 1BPS model, since the value of 
    sigma is close to 0.3 nm this value is reduced to 0.1 nm.
    """
    if r < r0:
        return dg_ali(r0, sigma,r0=r0)  # = Slope of g(r0) = dg(r0)
    elif r < sigma:
        return -(8 * sigma**6) / (r**7)
    else:
        return -(8 * sigma**8) / (r**9)


def h_ali(r, sigma,r0=0.3):
    """
    The parameter r0 is a distance where for r<r0 the potential is linearly extrapolated to avoid
    errors from GROMACS about inf, nan or very large entries for .xvg files.
    This value is typically assumed to be 0.3 for proteins but in 1BPS model, since the value of 
    sigma is close to 0.3 nm this value is reduced to 0.1 nm.
    """
    if r < r0:
        return (r0 * dh_ali(r, sigma,r0=r0) + h_ali(r0, sigma,r0=r0)) - dh_ali(
            r, sigma,r0=r0
        ) * r  # Linear function with slope of h(r0)
    else:
        return (sigma / r) ** 8


def dh_ali(r, sigma,r0=0.3):
    """
    The parameter r0 is a distance where for r<r0 the potential is linearly extrapolated to avoid
    errors from GROMACS about inf, nan or very large entries for .xvg files.
    This value is typically assumed to be 0.3 for proteins but in 1BPS model, since the value of 
    sigma is close to 0.3 nm this value is reduced to 0.1 nm.
    """

    if r < r0:
        return (8 * sigma**8) / (r0**9)  # = Slope of h(r0) = dh(r0)
    else:
        return (8 * sigma**8) / (r**9)
