# -*- coding: utf-8 -*-
"""
top file creator.

:Authors:
    Mark Driver <mdd31>
"""


import logging

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_top_contents(**kwargs):
    """"""
    top_contents = write_defaults(**kwargs.get("defaults", {}))
    top_contents += "\n"
    top_contents += write_itp_inclusions(*kwargs.get("itpfiles", []))
    top_contents += "\n"
    top_contents += write_system_information(kwargs.get("name"))
    top_contents += "\n"
    LOGGER.debug("molecules: %s", kwargs.get("molecules"))
    top_contents += write_molecules(**kwargs.get("molecules", {}))
    return top_contents


def write_defaults(**kwargs):
    """"""
    defaults = """[ defaults ]
; nbfunc  comb-rule  gen-pairs	 fudgeLJ  fudgeQQ
    {nbfunc}        {comb_rule}           {gen_pairs}	   {fudgeLJ}      {fudgeQQ}
""".format(
        **kwargs
    )

    return defaults


def write_itp_inclusions(*args):
    """"""
    inclusions = ""
    for itp_filename in args:
        inclusions += '#include "{}"\n'.format(itp_filename)
    return inclusions


def write_system_information(name):
    """"""
    system_inf = """[ system ]
; Name
{}
""".format(
        name
    )
    return system_inf


def write_molecules(**kwargs):
    """"""
    molecules_section = """[ molecules ]
; Compound	#mols
"""
    LOGGER.debug("mol section args: %s", kwargs)
    for mol_name, frequency in kwargs.items():
        molecules_section += "{}    {}\n".format(mol_name, str(frequency))

    return molecules_section
