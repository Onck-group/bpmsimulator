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


#### Simulation steps

A droplet simulations consists out of five steps:

1. Create droplet in a compact simulation box.
2. Equilibration (small_EQ): Equilibrate the droplet in the compact shape running initial period of MD simulation, generating initial velocities under temperature conditions. This is designed to relax the chains into more natural conformations.
3. Expand simulation box: Increase periodic boundary conditions to add extra volume to the simulation. Broken molecules (caused by the PBCs in the compact simulation box) are made whole again.
4. Energy minimisation (large_EM): Reduce internal energy created when making broken molecules whole again. This helps holding the droplet together now that the simulation box has expanded.
5. Equilibration (large_EQ): Running simulation to obtain the phase separated state. A small amount of molecules will separate from the dense phase (droplet) and enter the dilute phase (monomers). The system is converged when the densities in the dense and dilute phase are constant. Note that there are still molecules exchanging between dense and dilute phase!

### Multi-molecule: Slab

To be implemented.



## Custom MDP file options for simulations.

Simulations run using GROMACS specify instructions in an MDP file for each stage in the process.
The MDP files specifies the settings used for molecular dynamics simulations in GROMACS ([see here for full file details](https://manual.gromacs.org/documentation/2018/user-guide/mdp-options.html)).
There are three types of MDP file collections that can be used in simulations:

1. Default MDP files- standard files used if none are specified.
2. MDP files specified with `mdpfiles`- used when you have existing MDP files that you wish to use instead of defaults.
3. MDP files created per simulation using `mdpsettings`- used to create MDP files on the fly for use in your specific calculation.



### MDP file types

An MDP file is required for each call to grompp/mdrun per simulaiton run. Depending on the type of simulation, a different set of MDP files is required. These are passed to the simulation arguments as a dictionary, containing the calculation stage name and the (absolute) filepath to the MDP file.

#### Single molecule simulation MDP files

There are three stages that require an MDP file which are labelled as follows:

1. `EM`: Energy minimisation MDP file
2. `EQ`: Equilibration MDP file
3. `MD`: MD production MDP file

These labels are used as the keys in the `mdpfiles` or `mdpsettings` dictiionaries to specify files or MDP settings for each calculation stage.

#### Droplet simulation MDP files

There are three stages that require an MDP file which are labelled as follows:

1. `small_EQ`: Equilibration of the small box
2. `large_EM`: Energy minimisation of the large box
3. `large_EQ`: Equilibration of the large box.

These labels are used as the keys in the `mdpfiles` or `mdpsettings` dictionaries to specify files or MDP-settings for each calculation stage.

### Default MDP files

Default MDP files can be found in the [resources](https://github.com/mdd31/bpmsimulator/tree/master/bpmsimulator/resources) directory, in folders named according to the CG method. 

### Specifying existing MDP files using `mdpfiles`

If you do not want to use the default MDP files, then you can specify existing MDP files you have previously created to be used for the calculation. This requires the use of the `mdpfiles` key word argument in job creation calls detailed above. If this option is used then all MDP file locations need to be specified in the provided dictionary, otherwise the calculation will fail.


### Creating custom MDP files using `mdpsettings`

Instead of specifying file paths to pre-existing MDP files, custom files can be created instead. This involve invoking the `mdpsettings` key word argument on input. Updated values for the quantities you wish to change need to be included in the dictionary. For settings (and job sections) not specified, it uses default values found in the gromacsdefaults file ([found here](https://github.com/mdd31/bpmsimulator/blob/master/bpmsimulator/information/gromacsdefaults.py)). Note that some extra work is required to ensure proper functioning for droplet (and multimolecule simulations).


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

### Customising SLURM Settings 

The default slurm settings are provided to allow you to start simualtions running quickly on 
existing HPC infrastructure available to the group with non-optimised settings.
It is possible to update the default dictionaries or create your own to details all the required settings for your specific set up.

#### Using JSON files.

For ease of use and updating the default settings described in the previous section are all contained in JSON files ([located here](https://github.com/mdd31/bpmsimulator/tree/master/bpmsimulator/resources/slurmdefaults)), which can be used to provide examples of which variable can be set when creating jobs. In `bpmsimulator.information.slurmdefaults` ([located here](https://github.com/mdd31/bpmsimulator/blob/master/bpmsimulator/information/slurmdefaults.py)) there is a method to read in a json file containing slurm settings that can be used for reading in custom settings.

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

