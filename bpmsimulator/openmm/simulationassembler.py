# -*- coding: utf-8 -*-
"""

Script for creating OpennMM simulations for a given single molecule input.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
from simtk.openmm import app
import simtk.openmm as mm
from simtk import unit
from sys import stdout


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

# http://openmm.org/tutorials/hkmt_tip4pew/
# http://docs.openmm.org/7.2.0/userguide/application.html

def read_pdb(pdb_filename):
    ""
    return app.PDBFile(pdb_filename)

def create_forcefield(forcefield_files):
    ""
    return app.ForceField(*forcefield_files)


def create_modeller(pdb, forcefield, modeller_pdb, solventmodel='tip3p', padding=1.0,
                    positiveIon="Na+"):
    ""
    modeller = app.Modeller(pdb.topology, pdb.positions)
    result = modeller.addHydrogens(forcefield)
    LOGGER.debug("Hydrogen addtion result: %s", result)
    modeller.addSolvent(forcefield, model=solventmodel,
                        padding=padding*unit.nanometers, positiveIon=positiveIon)
    app.PDBFile.writeFile(modeller.topology, modeller.positions,
                          open(modeller_pdb, 'w'))
    return modeller
    
    
def create_system(forcefield, modeller, nonbondedcutoff=1.0):
    ""
    system = forcefield.createSystem(modeller.topology, nonbondedMethod=app.PME,
                                     nonbondedCutoff=nonbondedcutoff*unit.nanometers,
                                     ewaldErrorTolerance=0.0005)
    return system

def create_integrator(temperature=300.0, friction=1.0, timestep=2.0):
    ""
    integrator = mm.LangevinIntegrator(temperature*unit.kelvin, friction/unit.picoseconds,
    timestep*unit.femtoseconds)
    integrator.setConstraintTolerance(0.00001)
    return integrator

def create_simulation(modeller, system, integrator, platform_type, platform_properties):
    ""
    platform = mm.Platform.getPlatformByName(platform_type)
    properties = platform_properties
    simulation = app.Simulation(modeller.topology, system, integrator, platform,
    properties)
    simulation.context.setPositions(modeller.positions)
    return simulation

def minimize_simulation(simulation):
    ""
    simulation.minimizeEnergy()

def equilibrate_simulation(simulation, equil_steps=100, temperature=300):
    ""
    # equilibrate for 100 steps
    simulation.context.setVelocitiesToTemperature(temperature*unit.kelvin)
    LOGGER.info('Equilibrating...')
    simulation.step(equil_steps)


def append_reporters(simulation, trajectory_filename, state_filename,
                     checkpoint_filename='checkpnt.chk',
                     trajectory_frame_interval=1000, ntimesteps=50000000,
                     checkpoint_interval=5000):
    ""
    # append reporters
    simulation.reporters.append(app.DCDReporter(trajectory_filename, trajectory_frame_interval))
    simulation.reporters.append(app.StateDataReporter(state_filename, trajectory_frame_interval,
                                                  step=True,
    potentialEnergy=True, temperature=True, progress=True, remainingTime=True,
    speed=True, totalSteps=ntimesteps, separator='\t'))
    simulation.reporters.append(app.CheckpointReporter(checkpoint_filename,
                                                       checkpoint_interval))

def run_production(simulation, ntimesteps=50000000):
    ""
    # default run 100 ns of production simulation assuming 2fs time step
    LOGGER.info('Running Production...')
    simulation.step(ntimesteps)

def setup_simulation(pdb_filename, modeller_pdb, platform_type, platform_properties, forcefield_files, **kwargs):
    ""
    pdb = read_pdb(pdb_filename)
    forcefield = create_forcefield(forcefield_files)
    modeller = create_modeller(pdb, forcefield, modeller_pdb,
                               solventmodel=kwargs.get("solventmodel",'tip3p'),
                               padding=kwargs.get("padding",1.0),
                               positiveIon=kwargs.get("positiveIon", "Na+"))
    system = create_system(forcefield, modeller, nonbondedcutoff=kwargs.get("nonbondedcutoff",1.0))
    integrator = create_integrator(temperature=kwargs.get("temperature", 300.0),
                                   friction=kwargs.get("friction",1.0),
                                   timestep=kwargs.get("timestep",2.0))
    simulation = create_simulation(modeller, system, integrator, platform_type, platform_properties)
    return simulation

def run_simulation(simulation, trajectory_filename, state_filename, **kwargs):
    ""
    minimize_simulation(simulation)
    equilibrate_simulation(simulation, equil_steps=kwargs.get("equil_steps",100),
                           temperature=kwargs.get("temperature",300.0))
    append_reporters(simulation, trajectory_filename, state_filename,
                     checkpoint_filename=kwargs.get("checkpoint_filename", "checkpnt.chk"),
                     trajectory_frame_interval=kwargs.get("trajectory_frame_interval", 1000),
                     ntimesteps=kwargs.get("ntimesteps", 50000000),
                     checkpoint_interval=kwargs.get("checkpoint_interval",5000)
                     )
    run_production(simulation, ntimesteps=kwargs.get("ntimesteps", 50000000))