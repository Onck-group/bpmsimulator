# -*- coding: utf-8 -*-
"""
JSON input reading.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import json
import jsonschema

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

JSON_SCHEMA_PATH = (
    pathlib.Path(__file__).parents[1] / "resources/jsonschema/input.schema.json"
)


def read_and_validate_input(input_filename, schema_path=JSON_SCHEMA_PATH):
    """"""
    json_dict = read_json_file(input_filename)
    try:
        validate_against_schema(json_dict, schema_path)
    except jsonschema.ValidationError as err:
        raise err

    return json_dict


def validate_against_schema(json_dict, schema_path):
    """"""
    schema = read_json_file(schema_path)
    jsonschema.validate(json_dict, schema)


def read_json_file(json_filename):
    """Read a JSON file.

    Parameters
    ----------
    json_filename : str
        JSON filename.

    Returns
    -------
    dict
        JSON file contents.

    """
    json_dict = None
    with open(json_filename, "r") as json_stream:
        json_dict = json.load(json_stream)
    return json_dict
