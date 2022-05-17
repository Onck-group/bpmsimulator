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
* 3BPN (Based on the TIS model of Best and coworkers), modified by Mark Driver for 1BPA compatability.
* 3SPN ( of de Pablo and coworkers). Not complete- partial force implementation.

## Molecular Dynamics engine

The dynamics simulations are not run in BPMSimulator itself, it is just a wrapper.
Currently GROMACS (v2016-2019 required) is the only fully supported MD engine.
Work has been undertaken to provide bindings to OpenMM, but this is still a work in progress.

## Simulation types

Simulation systems can be set up using different system configurations, described below.
The new standard data format required for molecule infomraiton specification is 

### JSON input

The current extension to support multiple molecule types has lead to the definition 
of a new format for input. This is based on JavaScript Object Notation (JSON). 
This was chosen due to the extensible nature and human-readable formatting.

To aid with the creation of the appropriate JSON input, the module jsoninputconverter
was created. Example uses are discussed in the next section.This can be imported
for use using the following command:

```
import bpmsimulator.io.jsoninputconverter as jsoninputconverter
```

#### Creating single molecule system json

The creation JSON inputs for single molecule simulations can be done from FASTA
sequences using:

```
jsoninputconverter.create_singlemol_json(JSON_FILENAME, SEQUENCE,
                                                 mol_name=MOL_NAME)
```

Where JSON_FILENAME is the outputfilename, SEQUENCE is the FASTA sequence in a string
and MOL_NAME is the name of the molecule.

#### Creating multimolecule system json

This requires a slightly more complex set up becasue you have to generate a
 list of all molecules with frequency information.
 The example below generate a system containing three copies of the 'Nup49start' molecule.
 
 ```
 molecule_data_list = [{"mol_name":"Nup49start",
                               "sequence":"MFGLNKASST", 
                               "frequency": 3}]
 jsoninputconverter.create_multimolecule_json(JSON_FILENAME, molecule_data_list, target_species="Nup49start")
 ```
 
 Where JSON_FILENAME is the outputfilename for the resultant JSON, 
 molecule_data_list is the list of components in the system.
 molecule_data_list is a list of dictionaries, with each dictionary corresponding to information about a single component.
 Each dictionary must contain:
 
 * `mol_name`: name of the species in the simulation. Avoid special characters in this name.
 * `sequence`: the FASTA sequence for the protein or nucleic acid.
 * `frequency`: the number of copies of the molecule to be included in the simulation box
 * `mol_type`: the type of molecule, either 'protein' or 'nucleic_acid'. Optional, Default is 'protein'.

The same multimolecule JSON can be used in both a slab and droplet simulation as input.

##### Modifying Concentration

The concentration in a multimolecule droplet simulation is specificed in
the input JSON. This is done through the use of additional keywords in the 
create_multimolecule_json:

1. `conc_type`: specifies whether the concentration value corresponds to molecule or bead concentration  and has values of either `molecele` or `bead`
2. `target_species`: if `conc_type="molecule"` this specifies which species to use: default is all molecules (value of `"ALL_MOLECULES"`)
3. `target_conc`: Target concentration for computing required box volume, in micromoles ($\mu M$). Default is 200.0

Note that for `target_species` the name should match the `"mol_name"` of the molecule to be used, as in the example in the previous section.

##### Modifying z direction scaling

The z-direction scaling for a slab simulation is also controlled through the 
input JSON. This is done through the additional keyword in the create_multimolecule_json input:

1. `scale_factor`: Specifies z direction scaling for slab simulations. Default is 10.
4

### JSON Schema and Validation

This work is still in progress. Reasoning behind the choice of choosing JSON as
the main information input format was the ability to define a Schema to 
quantify the object structure. 

### Single molecule simulations

The below example is designed to generate simulation scripts for a list of
single moelcule inputs, `INPUT_FILES`. `jobmaker.create_single_mol_job_folder` 
is then used to create a directory to contain the python script and SLURM 
submission script for a simulation, providing a self-contained runtime environment.

```
import logging
import glob
import bpmsimulator.utils.jobmaker as jobmaker
from bpmsimulator.information.slurmdefaults import NIEUWPOORT_SINGLE_MOL

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


INPUT_FILES = glob.glob("processedstructures/Sequence_Ali/N*.json")

def create_onecorecalcs():
    """
    
    Returns
    -------
    None.
    """
    for input_file in INPUT_FILES:
        LOGGER.info("Generating file for: %s", input_file)
        jobmaker.create_single_mol_job_folder(input_file, input_suffix=".json",
                                   input_type="JSON",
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

#### Simulation steps

When a Single molecule simulation is run there are three stages to the simulation:

1. Energy minimisation (EM)- relax input structure to a more natural shape
2. Equilibration (EQ)- Equilibrate the molecule, running initial period of MD simulation, generating initial velocities under temperature conditions.
3. Production (MD)- Continue running simulation to collect simulation data on molecule properties.

### Multi-molecule: Droplet

A similar process can be used to create inputs for droplet simulations.


```
"""
Example script for building droplet simulations.

This script builds three separate droplet simulations based on those present in

                          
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

# Dictionary containing molecule type + frequency for each simulation to be created
INPUT_COMPOSITIONS = [filename.absolute().as_posix() for filename in INPUT_FILE_DIRECTORY.glob('*.json')]
                                     
def create_example_droplet_calcs():
    """
    
    Returns
    -------
    None.
    """
    for input_name in INPUT_COMPOSITIONS:
        LOGGER.info("Generating file for: %s", input_name)
        input_composition = INPUT_COMPOSITIONS[input_name]
        jobmaker.create_droplet_job_folder(input_composition, input_name, input_suffix=".json",
                                   input_type="JSON",
                                   holding_directory="dropletcalcs",
                                   SLURM_ARGS=NIEUWPOORT_SETTINGS,
                                   protein_type="1BPAcatpi",
                                   random_ordering=True,
                                   )
    jobmaker.create_batch_submit("dropletcalcs")
    
def main():
    create_example_droplet_calcs()
    
if __name__ == '__main__':
    main()
```

#### Simulation steps

A droplet simulations consists out of six steps:

1. Create droplet in a compact simulation box.
2. Equilibration (small_EQ): Equilibrate the droplet in the compact shape running initial period of MD simulation, generating initial velocities under temperature conditions. This is designed to relax the chains into more natural conformations.
3. Equilibration with NPT (small_EQ_NPT): Equilibrate the droplet in the compact shape with isotropic pressure coupling, to further compact the droplet.
4. Expand simulation box: Increase periodic boundary conditions to add extra volume to the simulation. Broken molecules (caused by the PBCs in the compact simulation box) are made whole again.
5. Energy minimisation (large_EM): Reduce internal energy created when making broken molecules whole again. This helps holding the droplet together now that the simulation box has expanded.
6. Equilibration (large_EQ): Running simulation to obtain the phase separated state. A small amount of molecules will separate from the dense phase (droplet) and enter the dilute phase (monomers). The system is converged when the densities in the dense and dilute phase are constant. Note that there are still molecules exchanging between dense and dilute phase!

### Multi-molecule: Droplet No NPT

A similar process can be used to create inputs for droplet simulations.


```
"""
Example script for building droplet simulations.

This script builds three separate droplet simulations based on those present in

                          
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

# Dictionary containing molecule type + frequency for each simulation to be created
INPUT_COMPOSITIONS = [filename.absolute().as_posix() for filename in INPUT_FILE_DIRECTORY.glob('*.json')]
                                     
def create_example_droplet_calcs():
    """
    
    Returns
    -------
    None.
    """
    for input_name in INPUT_COMPOSITIONS:
        LOGGER.info("Generating file for: %s", input_name)
        input_composition = INPUT_COMPOSITIONS[input_name]
        jobmaker.create_droplet_job_folder(input_composition, input_name, input_suffix=".json",
                                   npt=False,
                                   input_type="JSON",
                                   holding_directory="dropletcalcs",
                                   SLURM_ARGS=NIEUWPOORT_SETTINGS,
                                   protein_type="1BPAcatpi",
                                   random_ordering=True,
                                   )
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

A similar process can be used to create inputs for slab simulations.


```
"""
Example script for building droplet simulations.

This script builds three separate droplet simulations based on those present in

                          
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

# Dictionary containing molecule type + frequency for each simulation to be created
INPUT_COMPOSITIONS = [filename.absolute().as_posix() for filename in INPUT_FILE_DIRECTORY.glob('*.json')]
                                     
def create_example_droplet_calcs():
    """
    
    Returns
    -------
    None.
    """
    for input_name in INPUT_COMPOSITIONS:
        LOGGER.info("Generating file for: %s", input_name)
        input_composition = INPUT_COMPOSITIONS[input_name]
        jobmaker.create_slab_job_folder(input_composition, input_name, input_suffix=".json",
                                   input_type="JSON",
                                   holding_directory="dropletcalcs",
                                   SLURM_ARGS=NIEUWPOORT_SETTINGS,
                                   protein_type="1BPAcatpi",
                                   random_ordering=True,
                                   )
    jobmaker.create_batch_submit("dropletcalcs")
    
def main():
    create_example_droplet_calcs()
    
if __name__ == '__main__':
    main()
```

#### Simulation steps

A slab simulations consists of seven steps:

1. Create droplet/pellet in a compact simulation box.
2. Energy minimisation (small_EM): Reduce internal energy to start molecule relaxation.
3. Equilibration (small_EQ): Equilibrate the droplet in the compact shape running initial period of MD simulation, generating initial velocities under temperature conditions. This is designed to relax the chains into more natural conformations.
4. Equilibration (small_EQ_NPT): Equilibrate under NPT conditions, with barostat in z direction.
5. Expand simulation box: Increase periodic boundary conditions to add extra volume to the simulation. Broken molecules (caused by the PBCs in the compact simulation box) are made whole again.
6. Energy minimisation (large_EM): Reduce internal energy created when making broken molecules whole again. This helps holding the droplet together now that the simulation box has expanded.
7. Equilibration (large_EQ): Running simulation to obtain the phase separated state. A small amount of molecules will separate from the dense phase (droplet) and enter the dilute phase (monomers). The system is converged when the densities in the dense and dilute phase are constant. Note that there are still molecules exchanging between dense and dilute phase!

##### Extra Keyword arguments

The following extra keyword arguments are required in slab simualtions to specify
a specific slab plane size at the start of simulations:

1. `fixed_plane` is used to determine if a fixed plane size should be used. Default is False.
2. `plane_length` is the size of the plane in Angstroms. This should be determined by the user.

`plane_length` should be sufficiently large to avoid self interactions between
molecules with images of themselves. For collapsed random coil like polymer chains
this is less than the polymer chain length.

## Custom MDP file options for simulations.

Simulations run using GROMACS specify instructions in an MDP file for each stage in the process.
The MDP files specifies the settings used for molecular dynamics simulations in GROMACS ([see here for full file details](https://manual.gromacs.org/documentation/2018/user-guide/mdp-options.html)).
There are three types of MDP file collections that can be used in simulations:

1. Default MDP files- standard files used if none are specified.
2. MDP files specified with `mdpfiles`- used when you have existing MDP files that you wish to use instead of defaults.
3. MDP files created per simulation using `mdpsettings`- used to create MDP files on the fly for use in your specific calculation.


For example mdpsettings for droplet simulations can be updated using the following format:
```
# For each simulation step the MDP-settings can be customized using the following dictionary
MDP_SETTINGS = {'small_EM' : {},
                'small_EQ' : {},
                'large_EM' : {},
                'large_EQ' : {}}

# Custom settings can be included in the dictionary. 
#include these in your creation with the kwarg call: mdpsettings=MDP_SETTINGS
```

Please look in the `bpmsimulator.information.gromacsdefaults` script for default settings used.
Note that the defaults for each type of job correspond to the settings for single
molecule calculations, so extra care must be taken for droplet simulations.

### MDP file types

An MDP file is required for each call to grompp/mdrun per simulaiton run.
Depending on the type of simulation, a different set of MDP files is required.
These are passed to the simulation arguments as a dictionary, containing the calculation stage name and the (absolute) filepath to the MDP file.

#### Single molecule simulation MDP files

There are three stages that require an MDP file which are labelled as follows:

1. `EM`: Energy minimisation MDP file
2. `EQ`: Equilibration MDP file
3. `MD`: MD production MDP file

These labels are used as the keys in the `mdpfiles` or `mdpsettings` dictiionaries to specify files or MDP settings for each calculation stage.

#### Droplet simulation MDP files

There are five stages that require an MDP file which are labelled as follows:

1. `small_EM`: Energy minimisation of the small box
2. `small_EQ`: Equilibration of the small box
3. `small_EQ_NPT`: Equilibration of the small box under NPT conditions.
4. `large_EM`: Energy minimisation of the large box
5. `large_EQ`: Equilibration of the large box.

These labels are used as the keys in the `mdpfiles` or `mdpsettings` dictionaries to specify files or MDP-settings for each calculation stage.


#### Droplet no NPT simulation MDP files

There are four stages that require an MDP file which are labelled as follows:

1. `small_EM`: Energy minimisation of the small box
2. `small_EQ`: Equilibration of the small box
3. `large_EM`: Energy minimisation of the large box
4. `large_EQ`: Equilibration of the large box.

These labels are used as the keys in the `mdpfiles` or `mdpsettings` dictionaries to specify files or MDP-settings for each calculation stage.

#### Slab simulation MDP files

There are five stages that require an MDP file which are labelled as follows:

1. `small_EM`: Energy minimisation of the small box
2. `small_EQ`: Equilibration of the small box
3. `small_EQ_NPT`: Equilibration of the small box under NPT conditions.
4. `large_EM`: Energy minimisation of the large box
5. `large_EQ`: Equilibration of the large box.

These labels are used as the keys in the `mdpfiles` or `mdpsettings` dictionaries to specify files or MDP-settings for each calculation stage.


### Default MDP files

Default MDP files can be found in the [resources](https://github.com/mdd31/bpmsimulator/tree/master/bpmsimulator/resources) directory, in folders named according to the CG method. 

### Specifying existing MDP files using `mdpfiles`

If you do not want to use the default MDP file settings, then you can specify existing MDP files you have previously created to be used for the calculation.
This requires the use of the `mdpfiles` key word argument in job creation calls detailed above. If this option is used then all MDP file locations need to be specified in the provided dictionary, otherwise the calculation will fail.


### Creating custom MDP files using `mdpsettings`

Instead of specifying file paths to pre-existing MDP files, custom files can be created instead.
This involve invoking the `mdpsettings` key word argument on input.
Updated values for the quantities you wish to change need to be included in the dictionary.
For settings (and job sections) not specified, it uses default values found in the gromacsdefaults file ([found here](https://github.com/mdd31/bpmsimulator/blob/master/bpmsimulator/information/gromacsdefaults.py)). 
Note that some extra work is required to ensure proper functioning for droplet (and multimolecule simulations).


#### Temperature and MDP settings.

The default temperature for simulaitons is 300K. If a different simulation
temperature is used, the mdpsettings infrastructure is used to generate
custom MDP files (with the same settings as the default protocol specified
for other variables) to set the temperature in simulations.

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
    slurmdefaults.PEREGRINE_DROPLET

With the first two used for single molecule simulations, and the last two 
for droplet simulations. THese parameters have been chosen to try to maximise calculation
efficiency, ensuring sufficient CPU resources are asssigned for GROMACS to run
 and saturate all CPUs with minimal load imbalance.

### Customising SLURM Settings 

The default slurm settings are provided to allow you to start simualtions running quickly on 
existing HPC infrastructure available to the group with non-optimised settings.
It is possible to update the default dictionaries or create your own to details all the required settings for your specific set up.

Updating existing settings can be done by updating an existing dictionary, or
creating your own following the same format at the defaults.

#### Using JSON files.

For ease of use and updating the default settings described in the previous section
are all contained in JSON files ([located here](https://github.com/mdd31/bpmsimulator/tree/master/bpmsimulator/resources/slurmdefaults)), which can be used to provide examples of which variable can be set when creating jobs. In `bpmsimulator.information.slurmdefaults` ([located here](https://github.com/mdd31/bpmsimulator/blob/master/bpmsimulator/information/slurmdefaults.py)) 
there is a method to read in a json file containing slurm settings that can be used for reading in custom settings.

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

