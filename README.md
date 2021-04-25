# BPMSimulator

Module for creating and running simulations using the Bead per monomer class of
coarse grained force fields for biomolecules.

## Installation

### Clone the repository

Clone this repository using:

    git clone git@github.com:mdd31/bpmsimulator.git

Note that this requires you to set up ssh keys for github (see [github documentation](https://docs.github.com/en/github/authenticating-to-github/generating-a-new-ssh-key-and-adding-it-to-the-ssh-agent#generating-a-new-ssh-key "Generating a new SSH key and adding it to the ssh-agent")).
Change into the repository:

    cd bpmsimulator


### Python environment

Anaconda is advised for creation and use of this module. Please make sure an 
anaconda or miniconda distribution is installed on your system.


#### Peregrine

For those running simulations on Peregrine there are anaconda versions installed
using the module system. To load these into your working environment:

    module purge #remove any other modules loaded
    module add Anaconda3/2020.11


#### Environment installation and activation

Once anaconda is loaded, the envrionment with the required dependencies can be
installed with:

    conda env create -f environment.yml
    
This command only needs to be run once on each system you wish to use BPMSimulator on.
    
The created environment is called 1bpa and can be activated with:

    conda activate 1bpa
    
_Note_: if this does not work then you can use `source` instead (needed for Peregrine):

    source activate 1bpa 


Once you have created the environment on you system, you just need to activate it before use.

### Installing bpmsimulator

BPMSimulator can be installed using pip with:

    pip install .

In the top directory of this repository. It will then be available for use while
using the defined environment.

This provides access to the selection of tools required to create and run simulations.
For examples please see the following repositories:

[Droplet simulations](https://github.com/mdd31/droplettests)
[1BPAMDEngine](https://github.com/mdd31/1bpamdengine)


## Coarse grain descriptions implemented

The following coarse grain descriptions of biomolecules have been implemented:

* 1BPA
* 1BPA-cationpi (only suitable for single molecule calculations at present)
* 3BPN (TIS model of Best and coworkers). This is still under development.
* 3SPN ( of de Pablo and coworkers). Not complete- partial force implementation.

## Molecular Dynamics engine

The dynamics simulations are not run in BPMSimulator itself, it is just a wrapper.
Currently GROMACS (v2016-2019 required) is the only fully supported MD engine.
Work has been undertaken to provide bindings to OpenMM, but this is still a work in progress.

## Simulation types

Simulation systems can be set up using different system configurations, described below.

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

#### Simulation steps

When a Single molecule simulation is run there are three stages to the simulation:

1. Energy minimisation (EM)- relax input structure to a more natural shape
2. Equilibration (EQ)- Equilibrate the molecule, running initial period of MD simulation, generating initial velocities under temperature conditions.
3. Production (MD)- Continue running simulation to collect simulation data on molecule properties.

### Multi-molecule: Droplet

Simulation of a droplet of biomolecules is done by creating a dense droplet,
before expanding PBC volume. The same imports from the previous examples are also required.

In this case instead of a single filename being passed in, a dictionary containing a list of all the molecules and the number (frequency) is passed, and used to assemble an array of molecule.

```
import logging
import pathlib
import bpmsimulator.utils.jobmaker as jobmaker
import bpmsimulator.information.slurmdefaults as slurmdefaults

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

NIEUWPORT_DEFAULTS = slurmdefaults.NIEUWPOORT_DROPLET

INPUT_FILE_DIRECTORY = pathlib.Path(__file__).parent / "inputfiles"


fus10_filename = (INPUT_FILE_DIRECTORY /"FUS10.txt").absolute().as_posix()
fus165_filename = (INPUT_FILE_DIRECTORY /"FUS165.txt").absolute().as_posix()
fus267_filename = (INPUT_FILE_DIRECTORY /"FUS267.txt").absolute().as_posix()

INPUT_COMPOSITIONS = {"fus10_10":{"proteins":[{"filename":fus10_filename,
                                    "frequency":10,
                                                         }],},
                      "fus10_100":{"proteins":[{"filename":fus10_filename,
                                    "frequency":100,
                                                         }],},
                      "fus165_10":{"proteins":[{"filename":fus165_filename,
                                    "frequency":10,
                                                         }],},
                      }

def create_examplesmallfragment_calcs():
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
                                   SLURM_ARGS=NIEUWPORT_DEFAULTS,
                                   protein_type="1BPAcatpi",
                                   random_ordering=True)
    jobmaker.create_batch_submit("dropletcalcs")
```


#### Simulation steps

When a Droplet simulation is run there are five stages to the simulation:

1. Create small droplet 
2. Equilibration (smallEQ)- Equilibrate the droplet in the compact shape running initial period of MD simulation, generating initial velocities under temperature conditions. This is designed to relax the chains into more natural conformations.
3. Expand simulation box- increase periodic boundary conditions to add extra vacuum to the simulation.
4. Energy Minimisation (largeEM)- hold droplet together
5. Equilibraiton (largeEQ)- Running simulation to collect simulation data on molecule properties (start needs to be dropped before analysis is done).

### Multi-molecule: Slab

To be implemented.



## Custom MDP file options for simumlations.

Simulations run using GROMACS specify instructions in an MDP file for each stage in the process.
The 

### MDP file types


### Specifying existing MDP files using mdp


### Creating custom MDP files using `mdpsettings`




## SLURM queue details and module loading.

When using BPMSimulator on HPC systems in addition to the python script produced
from the jobmaker folder creation for your simulation type, there is also a 
SLURM submission script, containing informaiton for your HPC system.
The queueing variables, and modules to load before running simulations can be
specified using the `SLURM_ARGS` keyword argument for `jobmaker.create_*_job_folder`
methods.

This informaiton is used to set up the environment and assign HPC resources to
your calculation.

To view default parameters for Nieuwpoort or Peregrine:

    import bpmsimulator.information.slurmdefaults as slurmdefaults
    slurmdefaults.NIEUWPOORT_SINGLE_MOL
    slurmdefaults.PEREGRINE_SINGLE_MOL
    slurmdefaults.NIEUWPOORT_DROPLET

With the first two used for single molecule simualtions, and the last for droplet simulations.

### Batch submission

If you are creating inputs for multiple simulations to run at the same time,
submission of individual jobs to the queue is timeconsuming. 
If all jobs are contained in a defined directory, `holding_dir` then the
following command can be used to create a batch submission script:

    jobmaker.create_batch_submit(holding_dir, 
                                 submitfilenamepattern="*/*_submit.sh",
                                 outfile="job_submit.sh")

Where running `bash job_submit.sh` will submit all found jobs to the SLURM queue.


## Contribution guidelines ##

This code has not yet been released.
If you find any bugs please file an issue ticket.
Submission of pull requests for open issues or improvements are welcomed.
For information aobut how to do this please contact Mark Driver.

### Who do I talk to? ###

Any queries please contact Mark Driver.


## License

&copy; Mark Driver.

The license is still to be determined (possibly GPL or AGPL dependent on imports).

