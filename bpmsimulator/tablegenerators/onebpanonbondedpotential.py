# -*- coding: utf-8 -*-
"""
Create tabulated non bonded potentials for the 1BPA method, based on ion strength.

:Authors:
    Mark Driver <mdd31>
    Saber Shakibi <sbr-shakibi>
"""

import logging
import numpy as np
import bpmsimulator.tablegenerators.nonbondedpotentialcalculator as nonbondcalc
import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_non_bonded_potential_file(filename, ion_conc, temperature, sigma,r0=0.3,r_cut=5.0,r0_extrapolation=False):
    """"""
    potential_file_contents = generate_potentials(ion_conc, temperature, sigma,r0=r0,r_cut=r_cut,r0_extrapolation=r0_extrapolation)
    with open(filename, "w") as out_file:
        out_file.write(potential_file_contents)


def create_catpi_potential_file(filename, ion_conc, temperature, sigma,r0=0.3,r_cut=5.0):
    """"""
    potential_file_contents = generate_catpi_potentials(ion_conc, temperature, sigma,r0=r0,r_cut=r_cut)
    with open(filename, "w") as out_file:
        out_file.write(potential_file_contents)


def generate_potentials(ion_conc, temperature, sigma,r0=0.3,r_cut=5.0,r0_extrapolation=False):
    """"""
    r_coords_array = nonbondcalc.r_coords(r_cut=r_cut)
    coulomb_energy = coulombcalc.coulomb_energy_array(
        ion_conc, temperature, r_coords_array,r0=r0,r0_extrapolation=r0_extrapolation
    )
    coulomb_force = coulombcalc.coulomb_force_array(
        ion_conc, temperature, r_coords_array,r0=r0,r0_extrapolation=r0_extrapolation
    )
    disp6_energy =  dispersion6_energy_array(r_coords_array, sigma,r0=r0)
    disp6_force = dispersion6_force_array(r_coords_array, sigma,r0=r0)
    disp12_energy = dispersion12_energy_array(r_coords_array, sigma,r0=r0)
    disp12_force = dispersion12_force_array(r_coords_array, sigma,r0=r0)
    file_lines = []
    for i, r_coord in enumerate(r_coords_array):
        line_contents = "{:E}  {:E}  {:E}  {:E}  {:E}  {:E}  {:E} ".format(
            r_coord,
            coulomb_energy[i],
            coulomb_force[i],
            disp6_energy[i],
            disp6_force[i],
            disp12_energy[i],
            disp12_force[i],
        )
        file_lines.append(line_contents)
    return "\n".join(file_lines) + "\n"


def generate_catpi_potentials(ion_conc, temperature, sigma,r0=0.3,r_cut=5.0):
    """"""
    r_coords_array = nonbondcalc.r_coords(r_cut=r_cut)
    coulomb_energy = coulombcalc.coulomb_energy_array(
        ion_conc, temperature, r_coords_array,r0=r0
    )
    coulomb_force = coulombcalc.coulomb_force_array(
        ion_conc, temperature, r_coords_array,r0=r0
    )
    disp6_energy = cation_pi_dispersion6_energy_array(r_coords_array, sigma,r0=r0)
    disp6_force = cation_pi_dispersion6_force_array(r_coords_array, sigma,r0=r0)
    disp12_energy = cation_pi_dispersion12_energy_array(r_coords_array, sigma,r0=r0)
    disp12_force = cation_pi_dispersion12_force_array(r_coords_array, sigma,r0=r0)
    file_lines = []
    for i, r_coord in enumerate(r_coords_array):
        line_contents = "{:E}  {:E}  {:E}  {:E}  {:E}  {:E}  {:E} ".format(
            r_coord,
            coulomb_energy[i],
            coulomb_force[i],
            disp6_energy[i],
            disp6_force[i],
            disp12_energy[i],
            disp12_force[i],
        )
        file_lines.append(line_contents)
    return "\n".join(file_lines) + "\n"


def dispersion6_energy_array(r_coord_array, sigma,r0=0.3):
    """"""
    return [nonbondcalc.g_ali(r, sigma,r0=r0) for r in r_coord_array]


def dispersion6_force_array(r_coord_array, sigma,r0=0.3):
    """"""
    return [nonbondcalc.dg_ali(r, sigma,r0=r0) for r in r_coord_array]


def dispersion12_energy_array(r_coord_array, sigma,r0=0.3):
    """"""
    return [nonbondcalc.h_ali(r, sigma,r0=r0) for r in r_coord_array]


def dispersion12_force_array(r_coord_array, sigma,r0=0.3):
    """"""
    return [nonbondcalc.dh_ali(r, sigma,r0=r0) for r in r_coord_array]


def cation_pi_dispersion6_energy_array(r_coord_array, sigma,r0=0.3):
    """"""
    return [g_catpi(r, sigma,r0=r0) for r in r_coord_array]


def cation_pi_dispersion6_force_array(r_coord_array, sigma,r0=0.3):
    """"""
    return [dg_catpi(r, sigma,r0=r0) for r in r_coord_array]


def cation_pi_dispersion12_energy_array(r_coord_array, sigma,r0=0.3):
    """"""
    return [h_catpi(r, sigma,r0=r0) for r in r_coord_array]


def cation_pi_dispersion12_force_array(r_coord_array, sigma,r0=0.3):
    """"""
    return [dh_catpi(r, sigma,r0=r0) for r in r_coord_array]


# Functions for Cation pi 8-6


def h_catpi(r, sigma,r0=0.3):
    """"""
    if r < r0:
        return (r0 * dh_catpi(r, sigma) + h_catpi(r0, sigma)) - dh_catpi(r, sigma) * r
    else:
        return 3 * (sigma / r) ** 8


def dh_catpi(r, sigma,r0=0.3):
    """"""
    if r < r0:
        return dh_catpi(r0, sigma)
    else:
        return 24 * (sigma**8) / (r**9)


def g_catpi(r, sigma,r0=0.3):
    """"""
    if r < r0:
        return (r0 * dg_catpi(r, sigma) + g_catpi(r0, sigma)) - dg_catpi(r, sigma) * r
    else:
        return -4 * (sigma / r) ** 6


def dg_catpi(r, sigma,r0=0.3):
    """"""
    if r < r0:
        return dg_catpi(r0, sigma)
    else:
        return -24 * (sigma**6) / (r**7)
