# -*- coding: utf-8 -*-
"""

Script for running OpennMM simulations for a given single molecule input.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaassembler
import bpmsimulator.openmm.simulationassembler as simassembler
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import OnebpaNonbondedPotential
from bpmsimulator.classes.potential.onebpa.onebpacationpitpotential import OnebpaCationPiPotential

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_system_from_file(filename, **kwargs):
    ""
    ion_conc = kwargs.pop("ion_calc",150.0)
    temperature =kwargs.get("temperature", 300.0)
    default_potentials = {"1BPABONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "1BPAANGULAR":OnebpaAnglePotential(),
                             "1BPADIHEDRAL":OnebpaDihedralPotential(),
                             "1BPACOULOMB": OnebpaCoulombPotential(ion_conc, temperature),
                             "1BPADISPERSION":OnebpaDispersionPotential(),
                             }
    if "1BPAcatpi" == kwargs.get("protein_type",None):
        default_potentials["1BPACATIONPI"] = OnebpaCationPiPotential()
    potentials = kwargs.pop("potentials",default_potentials)
    return onebpaassembler.assemble_openmm_protein(filename, potentials, **kwargs)

def create_single_mol_sim_from_file(filename, **kwargs):
    ""
    pdb_filename, protein_system = create_system_from_file(filename, **kwargs)
    platform_type, platform_properties = simassembler.create_platform_and_properties(**kwargs)
    simulation = simassembler.setup_simulation(protein_system, platform_type, platform_properties, **kwargs)
    return pdb_filename, simulation
    
def run_simulation(simulation, **kwargs):
    ""
    trajectory_filename = kwargs.get("trajectory_filename", "traj.dcd")
    state_filename = kwargs.get("state_filename", "state.tsv")
    max_iters = kwargs.get("max_iters", 0)
    equil_steps=kwargs.get("equil_steps",50000)
    checkpoint_filename=kwargs.get("checkpoint_filename", "checkpnt.chk")
    pdb_filename=kwargs.get("pdb_filename", "structure.pdb")
    trajectory_frame_interval=kwargs.get("trajectory_frame_interval", 2500)
    ntimesteps=kwargs.get("ntimesteps", 50000000)
    checkpoint_interval=kwargs.get("checkpoint_interval",20000)
    simassembler.run_simulation(simulation, trajectory_filename=trajectory_filename,
                                state_filename=state_filename,
                                max_iters=max_iters,
                                equil_steps=equil_steps,
                                checkpoint_filename=checkpoint_filename,
                                pdb_filename=pdb_filename,
                                trajectory_frame_interval=trajectory_frame_interval,
                                ntimesteps=ntimesteps,
                                checkpoint_interval=checkpoint_interval)
