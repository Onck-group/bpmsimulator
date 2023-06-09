# -*- coding: utf-8 -*-
"""

Script for testing simulationassembler.

:Authors:
    Mark Driver <mdd31>

Attributes
----------
"""

import logging
import unittest
import pathlib
import os
from simtk.unit import Quantity, nanometer
from simtk import unit
from simtk.openmm import Vec3
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaproteinassembler
from bpmsimulator.classes.simulation.simulation import Simulation
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import (
    OnebpaAnglePotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import (
    OnebpaDihedralPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import (
    OnebpaCoulombPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import (
    OnebpaDispersionPotential,
)
import bpmsimulator.openmm.simulationassembler as simulationassembler

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class SimulationAssemblerTestCase(unittest.TestCase):
    """SimulationAssemblerTestCase."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_single_mol_json_file = (
            (parent_directory / "resources/jsonexamples/singlemolsystem.json")
            .absolute()
            .as_posix()
        )
        self.expected_pdb = (
            (parent_directory / "resources/onebpa/Nup49start.pdb").absolute().as_posix()
        )
        self.potentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "COULOMB": OnebpaCoulombPotential(150.0, 300),
            "DISPERSION": OnebpaDispersionPotential(),
        }
        self.actual_pdb, self.system = onebpaproteinassembler.assemble_openmm_protein(
            self.example_single_mol_json_file, self.potentials
        )
        self.integrator = simulationassembler.create_integrator(
            temperature=300.0, friction=0.1, timestep=20.0
        )
        (
            self.platform,
            self.platformProperties,
        ) = simulationassembler.create_cpu_properties()
        self.simulation = simulationassembler.create_simulation(
            self.system, self.integrator, 300, self.platform, self.platformProperties
        )
        self.trajectory_filename = "traj.dcd"
        self.state_filename = "state.csv"
        self.checkpoint_filename = "checkpoint.chk"
        self.pdb_filename = "structure.pdb"

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.simulation
        if os.path.isfile(self.trajectory_filename):
            os.remove(self.trajectory_filename)
        if os.path.isfile(self.state_filename):
            os.remove(self.state_filename)
        if os.path.isfile(self.checkpoint_filename):
            os.remove(self.checkpoint_filename)
        if os.path.isfile(self.actual_pdb):
            os.remove(self.actual_pdb)
        if os.path.isfile(self.pdb_filename):
            os.remove(self.pdb_filename)

    def test_create_cpu_properties(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        expected_properties = {"Threads": "1"}
        actual_platform, actual_properties = simulationassembler.create_cpu_properties()
        self.assertDictEqual(expected_properties, actual_properties)
        self.assertEqual("CPU", actual_platform.getName())

    def test_create_cuda_properties(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        expected_properties = {"CudaPrecision": "mixed"}
        (
            actual_platform,
            actual_properties,
        ) = simulationassembler.create_cuda_properties()

        if "CUDA" == actual_platform.getName():
            self.assertDictEqual(expected_properties, actual_properties)
        else:
            expected_properties = {"Threads": "1"}
            self.assertDictEqual(expected_properties, actual_properties)
            self.assertEqual("CPU", actual_platform.getName())

    def test_create_platform_and_properties(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        expected_properties = {"Threads": "1"}
        (
            actual_platform,
            actual_properties,
        ) = simulationassembler.create_platform_and_properties()
        self.assertDictEqual(expected_properties, actual_properties)
        self.assertEqual("CPU", actual_platform.getName())

    def test_create_integrator(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        actual_integrator = self.integrator
        self.assertEqual(0.1 / unit.picosecond, actual_integrator.getFriction())
        self.assertEqual(
            unit.Quantity(value=300.0, unit=unit.kelvin),
            actual_integrator.getTemperature(),
        )
        self.assertEqual(
            unit.Quantity(value=0.02, unit=unit.picosecond),
            actual_integrator.getStepSize(),
        )

    def test_create_simulation(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        system = self.simulation.system
        actual_topology = system.topology
        self.assertEqual(10, len(list(actual_topology.residues())))
        self.assertEqual(10, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(9, len(list(actual_topology.bonds())))
        openmm_system = system.openmmsystem
        self.assertEqual(10, openmm_system.getNumParticles())
        self.assertEqual(5, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=13.0, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=13.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=13.0), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
        actual_integrator = self.simulation.integrator
        self.assertEqual(0.1 / unit.picosecond, actual_integrator.getFriction())
        self.assertEqual(
            unit.Quantity(value=300.0, unit=unit.kelvin),
            actual_integrator.getTemperature(),
        )
        self.assertEqual(
            unit.Quantity(value=0.02, unit=unit.picosecond),
            actual_integrator.getStepSize(),
        )

    def test_minimize_and_equilibrate_simulation(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        simulationassembler.minimize_and_equilibrate_simulation(
            self.simulation, max_iters=1, equil_steps=1
        )

    def test_create_and_append_reporters(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        simulationassembler.create_and_append_reporters(
            self.simulation,
            self.trajectory_filename,
            self.state_filename,
            self.checkpoint_filename,
        )
        self.assertEqual(3, len(self.simulation.openmm_simulation.reporters))
        actual_reporter = self.simulation.openmm_simulation.reporters[0]
        self.assertEqual(self.state_filename, actual_reporter._out.name)
        self.assertEqual(1000, actual_reporter._reportInterval)
        actual_reporter = self.simulation.openmm_simulation.reporters[1]
        self.assertEqual(self.checkpoint_filename, actual_reporter._file)
        self.assertEqual(5000, actual_reporter._reportInterval)
        actual_reporter = self.simulation.openmm_simulation.reporters[2]
        self.assertEqual(self.pdb_filename, actual_reporter._out.name)
        self.assertEqual(1000, actual_reporter._reportInterval)

    def test_create_pdb_reporter(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        actual_reporter = simulationassembler.create_pdb_reporter(self.pdb_filename)
        self.assertEqual(self.pdb_filename, actual_reporter._out.name)
        self.assertEqual(1000, actual_reporter._reportInterval)

    def test_create_dcd_reporter(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        actual_reporter = simulationassembler.create_dcd_reporter(
            self.trajectory_filename
        )
        self.assertEqual(self.trajectory_filename, actual_reporter._out.name)
        self.assertEqual(1000, actual_reporter._reportInterval)

    def test_create_state_data_reporter(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        actual_reporter = simulationassembler.create_state_data_reporter(
            self.state_filename
        )
        self.assertEqual(self.state_filename, actual_reporter._out.name)
        self.assertEqual(1000, actual_reporter._reportInterval)

    def test_create_checkpoint_reporter(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        actual_reporter = simulationassembler.create_checkpoint_reporter(
            self.checkpoint_filename, 5000
        )
        self.assertEqual(self.checkpoint_filename, actual_reporter._file)
        self.assertEqual(5000, actual_reporter._reportInterval)

    def test_setup_simulation(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        actual_simulation = simulationassembler.setup_simulation(
            self.system, self.platform, self.platformProperties
        )
        system = actual_simulation.system
        actual_topology = system.topology
        self.assertEqual(10, len(list(actual_topology.residues())))
        self.assertEqual(10, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(9, len(list(actual_topology.bonds())))
        openmm_system = system.openmmsystem
        self.assertEqual(10, openmm_system.getNumParticles())
        self.assertEqual(5, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=13.0, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=13.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=13.0), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
        actual_integrator = actual_simulation.integrator
        self.assertEqual(0.1 / unit.picosecond, actual_integrator.getFriction())
        self.assertEqual(
            unit.Quantity(value=300.0, unit=unit.kelvin),
            actual_integrator.getTemperature(),
        )
        self.assertEqual(
            unit.Quantity(value=0.02, unit=unit.picosecond),
            actual_integrator.getStepSize(),
        )

    def test_run_production(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        simulationassembler.minimize_and_equilibrate_simulation(
            self.simulation, max_iters=1, equil_steps=1
        )
        simulationassembler.run_production(self.simulation, ntimesteps=1)

    def test_run_simulation(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        simulationassembler.run_simulation(
            self.simulation, max_iters=1, equil_steps=1, ntimesteps=1
        )
