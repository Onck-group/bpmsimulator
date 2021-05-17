# -*- coding: utf-8 -*-
"""
Writes python script for undertaking MD simulation with GROMACS.

Input commands

:Authors:
    Mark Driver <mdd31>
"""
import bpmsimulator.classes.potential as potential
import logging
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.information.threespndata as threespndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_gromacs_run_script(input_filename, out_filename, **kwargs):
    ""
    file_contents = generate_gromacs_run_data(input_filename, **kwargs)
    with open(out_filename, "w") as out_file:
        out_file.write(file_contents)


def generate_gromacs_run_data(input_filename, **kwargs):
    ""
    contents = generate_setup_section(input_filename, **kwargs)
    contents += generate_simulation_section(**kwargs)
    return contents
    

def generate_setup_section(input_filename, gmx_call="gmx", top_filename="polymer.top", input_type="AAstring",
                           ion_conc=150, temperature=300, **kwargs):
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
    if isinstance(gmx_call, str):
        gmx_call = '"{}"'.format(gmx_call)
    sim_type = kwargs.pop("sim_type", "singlemol")
    if isinstance(input_filename, str):
        loading = '''# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
import bpmsimulator.gromacs.simulationrunner as simulationrunner
import bpmsimulator.classes.potential as potential

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

SIM_TYPE = "{}"
GROMACS_CALL = {}
TOP_FILENAME = "{}"
INPUT_FILENAME = "{}"
INPUT_TYPE = "{}"
ION_CONC = {}
TEMPERATURE = {}
KWARGS = {}

'''.format(sim_type, gmx_call, top_filename, input_filename, input_type,
           ion_conc, temperature, kwargs)
    else:
        loading = '''# -*- coding: utf-8 -*-
"""
Script to run GROMACS 1BPA simulation.

:Authors:
    Mark Driver <mdd31>
"""

#Default modules
import logging
import bpmsimulator.gromacs.simulationrunner as simulationrunner
import bpmsimulator.classes.potential as potential

logging.basicConfig()
#LOGGER for debugging
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

SIM_TYPE = "{}"
GROMACS_CALL = {}
TOP_FILENAME = "{}"
INPUT_FILENAME = {}
INPUT_TYPE = "{}"
ION_CONC = {}
TEMPERATURE = {}
KWARGS = {}

'''.format(sim_type, gmx_call, top_filename, input_filename, input_type,
           ion_conc, temperature, kwargs)
    return loading
    
def generate_simulation_section(**kwargs):
    """Simulation running section.

    Parameters
    ----------
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    str
        DESCRIPTION.

    """
    
    return """return_code = simulationrunner.run_simulation(SIM_TYPE,
                                                              INPUT_FILENAME,
                                                              INPUT_TYPE,
                                                              top_filename=TOP_FILENAME,
                                                              gmx_call=GROMACS_CALL,
                                                              ion_conc=ION_CONC,
                                                              temperature=TEMPERATURE,
                                                              **KWARGS)

LOGGER.info("simulation return code: %s", return_code)

"""
    
