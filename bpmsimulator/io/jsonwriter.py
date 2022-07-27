# -*- coding: utf-8 -*-
"""
JSON file writing.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import json


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def write_json_file(json_dict, json_filename):
    """Write a JSON file.

    Parameters
    ----------
    json_filename : str
        JSON filename.

    Returns
    -------
    dict
        JSON file contents.

    """
    with open(json_filename, "w") as json_stream:
        json.dump(json_dict, json_stream, indent=4)
