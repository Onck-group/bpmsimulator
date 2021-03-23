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
For those running simulations on Peregrine you can load the miniconda module.

TODO: Check module list.


The envrionment with the required dependencies can be installed with:

    conda env create -f environment.yml
    
The created environment is called 1bpa and can be activated with:

    conda activate 1bpa
    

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

### Multi-molecule: Droplet

Simulation of a droplet of biomolecules is done by creating a dense droplet,
before expanding PBC volume.


### Multi-molecule: Slab

To be implemented.



## Contribution guidelines ###

This code has not yet been released.
If you find any bugs please file an issue ticket.
Submission of pull requests for open issues or improvements are welcomed.
For information aobut how to do this please contact Mark Driver.

### Who do I talk to? ###

Any queries please contact Mark Driver.


## License

&copy; Mark Driver.

The license is still to be determined (possibly GPL or AGPL dependent on imports).

