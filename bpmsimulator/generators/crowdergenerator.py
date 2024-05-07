# -*- coding: utf-8 -*-
"""
Factory methods for generating 1BPA protein descriptions from different sources.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import io
import copy
import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.generators.bondmapgenerator import generate_crowder_bondmap
from bpmsimulator.classes.monomer.crowdermonomer import CrowderMonomer
from bpmsimulator.classes.molecule.crowder import Crowder
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)



def generate_crowder_from_json_block(
    molecule_json,
    potentials,
    index_start=0,
    **kwargs,
):
    """

    Parameters
    ----------
    molecule_json : TYPE
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    # add logic here when extending JSON functionality to determine how to generate protein.
    name = molecule_json["mol_name"]
    if "sequence" in molecule_json.keys():
        monomer_list = molecule_json["sequence"]
        return generate_crowder_from_monomer_list(
                name,
                monomer_list,
                potentials,
                index_start=index_start,
            )

def generate_crowder_from_monomer_list(
    name, monomer_list, potentials, index_start=0
):
    """Generate 1BPA protein from residue sequence.

    Parameters
    ----------
    name : TYPE
        DESCRIPTION.
    residue_list : TYPE
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    position_generator : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    coordinates = coordgen.generate_bead_box(len(monomer_list), 6)
    monomers = create_monomers(monomer_list, coordinates, index_start=index_start)
    bondmap = generate_crowder_bondmap(len(monomers), index_start=index_start)
    return Crowder(
        name,
        monomers=monomers,
        bondmap=bondmap,
        potentials=potentials,
        )

def create_monomers(residue_list, positions, index_start=0):
    """

    Parameters
    ----------
    residue_list : TYPE
        DESCRIPTION.
    positions : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    monomers : TYPE
        DESCRIPTION.

    """
    monomers = {}

    for index, residue in enumerate(residue_list, start=index_start):
        monomer = CrowderMonomer(
            residue, positions[index-index_start], index, index + 1,
        )
        monomers[monomer.monomer_id] = monomer
    return monomers