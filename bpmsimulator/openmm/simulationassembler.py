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
from bpmsimulator.classes.simulation.simulation import Simulation


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

# http://openmm.org/tutorials/hkmt_tip4pew/
# http://docs.openmm.org/7.2.0/userguide/application.html


def create_cpu_properties(threads="1"):
    ""
    platform = mm.Platform.getPlatformByName("CPU")
    platform_properties = {"Threads":threads}
    return platform, platform_properties

def create_cuda_properties(precision='mixed'):
    ""
    platform, platform_properties = None, None
    try:
        platform = mm.Platform.getPlatformByName("CUDA")
        platform_properties = {'CudaPrecision': precision}
    except Exception as exp:
        LOGGER.warn("No CUDA platform found, reverting to default CPU")
        platform, platform_properties = create_cpu_properties()
    return platform, platform_properties

def create_platform_and_properties(platform="CPU", **kwargs):
    ""
    platform_type, platform_properties = None, None
    if platform == "CPU":
        platform_type, platform_properties = create_cpu_properties(threads=kwargs.get("threads","1"))
    elif platform == "GPU":
        platform_type, platform_properties = create_cuda_properties(precision=kwargs.get("precision","mixed"))
    return platform_type, platform_properties

def create_integrator(temperature=300.0, friction=12.4, timestep=20.0):
    ""
    integrator = mm.LangevinIntegrator(temperature*unit.kelvin, friction/unit.picoseconds,
    timestep*unit.femtoseconds)
    integrator.setConstraintTolerance(0.00001)
    return integrator

def create_simulation(system, integrator, temperature, platform_type, platform_properties):
    ""
    if isinstance(platform_type, mm.Platform):
        platform = platform_type
    else:
        platform = mm.Platform.getPlatformByName(platform_type)
    properties = platform_properties
    LOGGER.info("platform: %s", platform)
    LOGGER.info("platform properties: %s", platform_properties)
    simulation = Simulation(system, integrator, temperature, platform_type, platform_properties)
    return simulation

def minimize_and_equilibrate_simulation(simulation, max_iters=0, equil_steps=100):
    ""
    simulation.minimize(max_iters)
    # equilibrate for 100 steps
    LOGGER.info("Minimisation complete")
    simulation.equilibrate_simulation(equil_steps)

def create_and_append_reporters(simulation, trajectory_filename, state_filename,
                     checkpoint_filename='checkpnt.chk',
                     pdb_filename="structure.pdb",
                     trajectory_frame_interval=1000, ntimesteps=50000000,
                     checkpoint_interval=5000):
    ""
    # append reporters
    # simulation.add_reporter(create_dcd_reporter(trajectory_filename, trajectory_frame_interval))
    simulation.add_reporter(create_state_data_reporter(state_filename, trajectory_frame_interval,
                                                       ntimesteps=ntimesteps))
    simulation.add_reporter(create_checkpoint_reporter(checkpoint_filename,
                                                   checkpoint_interval))
    simulation.add_reporter(create_pdb_reporter(pdb_filename, trajectory_frame_interval))

def create_pdb_reporter(pdb_filename, frame_interval=1000):
    ""
    return app.PDBReporter(pdb_filename, frame_interval)

def create_dcd_reporter(trajectory_filename, trajectory_frame_interval=1000):
    ""
    return app.DCDReporter(trajectory_filename, trajectory_frame_interval)

def create_state_data_reporter(state_filename, trajectory_frame_interval=1000,ntimesteps=50000000):
    ""
    return app.StateDataReporter(state_filename, trajectory_frame_interval,
                                 step=True, potentialEnergy=True,
                                 temperature=True, progress=True,
                                 remainingTime=True, speed=True,
                                 totalSteps=ntimesteps, separator='\t')

def create_checkpoint_reporter(checkpoint_filename, checkpoint_interval):
    ""
    return app.CheckpointReporter(checkpoint_filename, checkpoint_interval)

def run_production(simulation, ntimesteps=50000000):
    ""
    # default run 100 ns of production simulation assuming 2fs time step
    simulation.run_production(ntimesteps)

def setup_simulation(system, platform_type, platform_properties,  **kwargs):
    ""
    temperature=kwargs.get("temperature", 300.0)
    integrator = create_integrator(temperature=temperature,
                                   friction=kwargs.get("friction",0.1),
                                   timestep=kwargs.get("timestep",20.0))
    LOGGER.info("integrator step size on creation: %s", integrator.getStepSize())
    simulation = create_simulation(system, integrator, temperature, platform_type, platform_properties)
    return simulation

def run_simulation(simulation, **kwargs):
    ""
    minimize_and_equilibrate_simulation(simulation,
                                        max_iters=kwargs.get("max_iters", 0),
                                        equil_steps=kwargs.get("equil_steps",50000),
                                        )
    trajectory_filename = kwargs.get("trajectory_filename", "traj.dcd")
    state_filename = kwargs.get("state_filename", "state.csv")
    create_and_append_reporters(simulation, trajectory_filename, state_filename,
                     checkpoint_filename=kwargs.get("checkpoint_filename", "checkpnt.chk"),
                     pdb_filename=kwargs.get("pdb_filename","structure.pdb"),
                     trajectory_frame_interval=kwargs.get("trajectory_frame_interval", 5000),
                     ntimesteps=kwargs.get("ntimesteps", 50000000),
                     checkpoint_interval=kwargs.get("checkpoint_interval",25000)
                     )
    run_production(simulation, ntimesteps=kwargs.get("ntimesteps", 50000000))