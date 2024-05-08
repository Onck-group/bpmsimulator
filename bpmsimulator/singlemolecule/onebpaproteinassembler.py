# -*- coding: utf-8 -*-
"""
1BPA protein system assembler for running calculations on a single protein.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
from bpmsimulator.io import jsoninputreader
from bpmsimulator.generators.onebpaproteingenerator import (
    generate_protein_from_json_block,
)
from bpmsimulator.generators.onebpaproteingenerator import (
    DEFAULT_POTENTIALS_FOR_GROM,
    DEFAULT_POTENTIALS_FOR_GROM_CATIONPI,
)
from bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def assemble_openmm_protein(filename, potentials, **kwargs):
    """"""
    system_input_data = jsoninputreader.read_json_file(filename)
    molecule_json = system_input_data["molecule"]
    protein = onebpagen.generate_protein_from_json_block(
        molecule_json, potentials, **kwargs
    )
    protein_system = SingleMoleculeSystem(
        protein, pbc_type=kwargs.get("pbc_type", "length"), make_openmm_system=True
    )
    pdb_filename = protein_system.create_system_pdb_file()
    return pdb_filename, protein_system


def assemble_gromacs_onebpa_protein(filename, potentials, **kwargs):
    """"""
    system_input_data = jsoninputreader.read_json_file(filename)
    molecule_json = system_input_data["molecule"]
    protein = onebpagen.generate_protein_from_json_block(
        molecule_json, potentials, **kwargs
    )
    system = SingleMoleculeSystem(protein, mdp_files=kwargs.get("mdpfiles"),)

    gromacs_files = system.get_gromacs_simulation_data(
        kwargs.pop("nonbonded_filename", "nonbondedtable.xvg"), **kwargs
    )

    protein_information_files = system.get_filename_data(**kwargs)
    return {
        **gromacs_files,
        "system": system,
        "system_inf_files": protein_information_files,
    }
