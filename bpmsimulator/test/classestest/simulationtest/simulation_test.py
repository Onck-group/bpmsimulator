# -*- coding: utf-8 -*-
"""
Script containing SingleMoleculeSystem test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import copy
import numpy as np
from openmm.unit import Quantity, nanometer
from openmm import unit
from openmm import Vec3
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
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import (
    OnebpaNonbondedPotential,
)
import bpmsimulator.openmm.simulationassembler as simassembler

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class SimulationTestCase(unittest.TestCase):
    """SingleMoleculeSystem Test case"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[2]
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
            "NONBONDED": OnebpaNonbondedPotential(150, 300),
        }
        self.actual_pdb, self.system = onebpaproteinassembler.assemble_openmm_protein(
            self.example_single_mol_json_file, self.potentials
        )
        self.integrator = simassembler.create_integrator(
            temperature=300.0, friction=1.0, timestep=2.0
        )
        self.platform, self.platformProperties = simassembler.create_cpu_properties()
        self.simulation = Simulation(
            self.system,
            self.integrator,
            temperature=300,
            platform=self.platform,
            platformProperties=self.platformProperties,
        )
        self.trajectory_filename = "traj.dcd"
        self.dcdreporter = simassembler.create_dcd_reporter(self.trajectory_filename)

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_pdb):
            os.remove(self.actual_pdb)
        if os.path.isfile(self.trajectory_filename):
            os.remove(self.trajectory_filename)
        del self.simulation
        del self.dcdreporter
        del self.platform
        del self.platformProperties
        del self.potentials

    def test_system(self):
        """Test expected information is stored.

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
        self.assertEqual(4, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=13.0, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=13.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=13.0), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)

    def test_topolgy(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        actual_topology = self.simulation.topology
        self.assertEqual(10, len(list(actual_topology.residues())))
        self.assertEqual(10, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(9, len(list(actual_topology.bonds())))

    def test_integrator(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        actual_integrator = self.simulation.integrator
        self.assertEqual(1.0 / unit.picosecond, actual_integrator.getFriction())
        self.assertEqual(
            unit.Quantity(value=300.0, unit=unit.kelvin),
            actual_integrator.getTemperature(),
        )
        self.assertEqual(
            unit.Quantity(value=0.002, unit=unit.picosecond),
            actual_integrator.getStepSize(),
        )

    def test_openmmsystem(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        openmm_system = self.simulation.openmmsystem
        self.assertEqual(10, openmm_system.getNumParticles())
        self.assertEqual(4, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=13.0, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=13.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=13.0), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)

    def test_openmm_simulation(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertNotEqual(None, self.simulation.openmm_simulation)

    def test_minimize(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.simulation.minimize(1)

    def test_add_reporter(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.simulation.add_reporter(self.dcdreporter)
        self.assertEqual(1, len(self.simulation.openmm_simulation.reporters))
        actual_reporter = self.simulation.openmm_simulation.reporters[0]
        self.assertEqual(self.trajectory_filename, actual_reporter._out.name)
        self.assertEqual(1000, actual_reporter._reportInterval)

    def test_set_velocities(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.simulation.set_velocities()

    def test_equilibrate_simulation(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.simulation.minimize(1)
        self.simulation.equilibrate_simulation(1)

    def test_run_production(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.simulation.minimize(1)
        self.simulation.equilibrate_simulation(1)
        self.simulation.run_production(1)
