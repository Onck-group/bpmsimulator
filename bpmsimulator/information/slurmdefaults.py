# -*- coding: utf-8 -*-
"""
SLURM subission data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import json

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

SLURM_RESOURCE_PATH = pathlib.Path(__file__).parents[1] / "resources/slurmdefaults"


def get_parameters_from_json_file(json_filename):
    """Get SLURM parameters from a JSON file.

    Parameters
    ----------
    json_filename : str
        JSON filename.

    Returns
    -------
    dict
        SLURM arguments for calculation.

    """
    parameter_dict = None
    with open(json_filename, "r") as json_stream:
        parameter_dict = json.load(json_stream)
    return parameter_dict


NIEUWPOORT_SINGLE_MOL = get_parameters_from_json_file(
    (SLURM_RESOURCE_PATH / "nieuwpoortdefaults.json").absolute().as_posix()
)

NIEUWPOORT_DROPLET = get_parameters_from_json_file(
    (SLURM_RESOURCE_PATH / "nieuwpoortdropletdefaults.json").absolute().as_posix()
)

HABROK_SINGLE_MOL = get_parameters_from_json_file(
    (SLURM_RESOURCE_PATH / "habrokdefaults.json").absolute().as_posix()
)
HABROK_DROPLET = get_parameters_from_json_file(
    (SLURM_RESOURCE_PATH / "habrokdropletdefaults.json").absolute().as_posix()
)

SNELLIUS_DROPLET = get_parameters_from_json_file(
    (SLURM_RESOURCE_PATH / "snelliusdropletdefaults.json").absolute().as_posix()
)
