# -*- coding: utf-8 -*-
"""
Writes python script for undertaking MD simulation with GROMACS.

Input commands

:Authors:
    Mark Driver <mdd31>
"""

import logging


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_gromacs_run_script(out_filename, **kwargs):
    ""
    file_contents = generate_gromacs_run_data(**kwargs)
    with open(out_filename, "w") as out_file:
        out_file.write(file_contents)


def generate_gromacs_run_data(**kwargs):
    ""
    contents = generate_setup_section(**kwargs)
    contents += generate_sys_assembly_section(**kwargs)
    contents += generate_calculation_section(*kwargs)
    
    

def generate_setup_section(**kwargs):
    """Generate setup section, defining imports, loggers and other required parts.
    
    Imports vary depending on requirements in system assembly section.

    Parameters
    ----------
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    str
        DESCRIPTION.

    """
    
    return ""
    
def generate_sys_assembly_section(**kwargs):
    """Variable construction per system type.

    Parameters
    ----------
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    str
        DESCRIPTION.

    """
    
    return ""
    
def generate_calculation_section(**kwargs):
    """Generate calculation section, where subprocess calls are located.
    
    Contains logging statements to make sure information is recorded.

    Parameters
    ----------
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    str
        DESCRIPTION.

    """
    
    return ""