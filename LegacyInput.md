# Legacy input examples

This contains details of the soon to be deprecated input formats for simulations,
using the previously default text file format, which is documented below.

#### Molecule input types

Molecule structures in the CG representation can be created from different sources.
The currently implemented input types for different biomolecules are described below.

__Proteins:__
* Protein single letter amino acid code sequence.


__Nucleic acids:__
* Single letter base residue code sequence.

The single letter sequnce text files have the following structure:

    %MOL_NAME
    SEQUENCE

Where *MOL_NAME* is the name for the molecule, and *SEQUENCE* is the residue sequence.

### Single molecule

This is used to run simulations on single biomolecule chains. This is to 
benchmark behaviour of coarse grained descriptions.

Example Script extract for 1BPA proteins taken from 1bpamdengine. Protein sequence files are contained in the "processedstructures/Sequence_Ali" directory in this example.

```
import logging
import glob
import bpmsimulator.utils.jobmaker as jobmaker
from bpmsimulator.information.slurmdefaults import NIEUWPOORT_SINGLE_MOL

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


INPUT_FILES = glob.glob("processedstructures/Sequence_Ali/N*")

def create_onecorecalcs():
    """
    
    Returns
    -------
    None.
    """
    for input_file in INPUT_FILES:
        LOGGER.info("Generating file for: %s", input_file)
        jobmaker.create_single_mol_job_folder(input_file, input_suffix="",
                                   holding_directory="gromacscalcs",
                                   SLURM_ARGS=NIEUWPOORT_SINGLE_MOL)
    jobmaker.create_batch_submit("gromacscalcs")
    
def main():
    """Method to generate inputs.
    Returns
    -------
    None.
    """
    create_onecorecalcs()

if __name__ == '__main__':
    main()
```


Example script extract taken from 3spnbenchmarking:

```
import logging
import glob
import bpmsimulator.utils.jobmaker as jobmaker

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


NIEUWPORT_DEFAULTS = {"walltime":"02-00:00:00",
                           "nodes":1,
                           "ntaskspernode":1,
                           "mailtype":"ALL",
                           "partition":"shortq",
                           "modules":["gromacs/2016.5-gcc-openmpi"],
                           "gmx_call":["mpirun", "gmx"],
                           "nthreads":1}


INPUT_FILES = glob.glob("sequencefiles/*.txt")



def create_onecorecalcs():
    """Create single core calculations of nucleic acid strands.
    

    Returns
    -------
    None.

    """
    for input_file in INPUT_FILES:
        LOGGER.info("Generating file for: %s", input_file)
        jobmaker.create_single_mol_job_folder(input_file, input_suffix=".txt",
                                   holding_directory="gromacscalcs",
                                   input_type="NAstring",
                                   cgna_type="3BPN",
                                   SLURM_ARGS=NIEUWPORT_DEFAULTS)
    jobmaker.create_batch_submit("gromacscalcs", 
                                 submitfilenamepattern="p*/p*_submit.sh",
                                 outfile="job_submit.sh")


```


### Multi-molecule: Droplet

Simulation of a droplet of biomolecules is done by creating a dense droplet,
before expanding PBC volume. The same imports from the previous examples are also required.

In this case instead of a single filename being passed in, a dictionary containing a list of all the molecules and the number (frequency) is passed, and used to assemble an array of molecule.

```
"""
Example script for building droplet simulations.

This script builds three separate droplet simulations:
'fus10_10'     - droplet with 10 FUS10 molecules
'fus165_100'   - droplet with 100 FUS165 molecules
'fus10_fus267' - droplet with 50 FUS10 molecules 
                            + 20 FUS267 molecules
                          
"""

import logging
import pathlib
import bpmsimulator.utils.jobmaker as jobmaker
import bpmsimulator.information.slurmdefaults as slurmdefaults

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

# Location of the sequence files
INPUT_FILE_DIRECTORY = pathlib.Path(__file__).parent / "inputfiles"

# Specify the molecules that are used
fus10_filename  = (INPUT_FILE_DIRECTORY /"FUS10.txt").absolute().as_posix()
fus165_filename = (INPUT_FILE_DIRECTORY /"FUS165.txt").absolute().as_posix()
fus267_filename = (INPUT_FILE_DIRECTORY /"FUS267.txt").absolute().as_posix()

# Dictionary containing molecule type + frequency for each simulation to be created
INPUT_COMPOSITIONS = {'fus10_10' : {'proteins' : [
                            {'filename' : fus10_filename, 'frequency' : 10},
                                                                    ],}, 
                      'fus165_100' : {'proteins' : [
                            {'filename' : fus165_filename, 'frequency' : 100},
                                                                    ],},
                      'fus10_fus267' : {'proteins' : [
                            {'filename' : fus10_filename,  'frequency' : 50},
                            {'filename' : fus267_filename, 'frequency' : 20},
                                                                    ],},
                      }
                                     
# For each simulation step the MDP-settings can be customized using the following dictionary
MDP_SETTINGS = {'small_EQ' : {},
                'large_EM' : {},
                'large_EQ' : {}}

# Import default slurm-settings for a droplet simulation on Nieuwpoort cluster
NIEUWPOORT_SETTINGS = slurmdefaults.NIEUWPOORT_DROPLET
# Customizations to these settings can be made by updating the dict values
NIEUWPOORT_SETTINGS['walltime'] = '01-00:00:00'


def create_example_droplet_calcs():
    """
    
    Returns
    -------
    None.
    """
    for input_name in INPUT_COMPOSITIONS:
        LOGGER.info("Generating file for: %s", input_name)
        input_composition = INPUT_COMPOSITIONS[input_name]
        jobmaker.create_droplet_job_folder(input_composition, input_name, input_suffix="",
                                   holding_directory="dropletcalcs",
                                   SLURM_ARGS=NIEUWPOORT_SETTINGS,
                                   protein_type="1BPAcatpi",
                                   random_ordering=True,
                                   mdpsettings=MDP_SETTINGS)
    jobmaker.create_batch_submit("dropletcalcs")
    
def main():
    create_example_droplet_calcs()
    
if __name__ == '__main__':
    main()
```
