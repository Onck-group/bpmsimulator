# -*- coding: utf-8 -*-
"""
Script containing singlemolrunner test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaassembler
import bpmsimulator.openmm.singlemolrunner as singlemolrunner
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential
from bpmsimulator.classes.periodboundary import PeriodicBoundary, Vec3
from simtk import unit
from simtk.unit import Quantity, nanometer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class SingleMolRunnerTestCase(unittest.TestCase):
    """Test case for single mol runner"""
    def setUp(self):
        """Set up for tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (parent_directory / "resources/onebpa/Nup49start.txt").absolute().as_posix()
        self.expected_pdb = (parent_directory / "resources/onebpa/Nup49start.pdb").absolute().as_posix()
        self.actual_filename, self.simulation = singlemolrunner.create_single_mol_sim_from_file(self.example_file)
        self.trajectory_filename = "traj.dcd"
        self.state_filename = "state.tsv"
        self.checkpoint_filename = "checkpoint.chk"
        self.pdb_filename = "structure.pdb"
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)
        if os.path.isfile(self.trajectory_filename):
            os.remove(self.trajectory_filename)
        if os.path.isfile(self.state_filename):
            os.remove(self.state_filename)
        if os.path.isfile(self.checkpoint_filename):
            os.remove(self.checkpoint_filename)
        if os.path.isfile(self.pdb_filename):
            os.remove(self.pdb_filename)
    def test_create_system_from_file(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        actual_filename, system = singlemolrunner.create_system_from_file(self.example_file,
                                                                          )
        with open(self.expected_pdb, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(actual_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        actual_topology = system.topology
        self.assertEqual(10, len(list(actual_topology.residues())))
        self.assertEqual(10, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(9, len(list(actual_topology.bonds())))
        openmm_system = system.openmmsystem
        self.assertEqual(10, openmm_system.getNumParticles())
        self.assertEqual(5, openmm_system.getNumForces())
        expected_box_vectors = [Quantity(value=Vec3(x=13.0, y=0.0, z=0.0), unit=nanometer),
                                Quantity(value=Vec3(x=0.0, y=13.0, z=0.0), unit=nanometer),
                                Quantity(value=Vec3(x=0.0, y=0.0, z=13.0), unit=nanometer)]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
    def test_create_single_mol_sim_from_file(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        actual_filename, simulation = self.actual_filename, self.simulation
        with open(self.expected_pdb, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(actual_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        actual_topology = simulation.topology
        self.assertEqual(10, len(list(actual_topology.residues())))
        self.assertEqual(10, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(9, len(list(actual_topology.bonds())))
        openmm_system = simulation.openmmsystem
        self.assertEqual(10, openmm_system.getNumParticles())
        self.assertEqual(5, openmm_system.getNumForces())
        expected_box_vectors = [Quantity(value=Vec3(x=13.0, y=0.0, z=0.0), unit=nanometer),
                                Quantity(value=Vec3(x=0.0, y=13.0, z=0.0), unit=nanometer),
                                Quantity(value=Vec3(x=0.0, y=0.0, z=13.0), unit=nanometer)]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
        actual_integrator = self.simulation.integrator
        self.assertEqual(0.1/unit.picosecond, actual_integrator.getFriction())
        self.assertEqual(unit.Quantity(value=300.0, unit=unit.kelvin), actual_integrator.getTemperature())
        self.assertEqual(unit.Quantity(value=0.02, unit=unit.picosecond), actual_integrator.getStepSize())
    def test_run_simulation(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        singlemolrunner.run_simulation(self.simulation, max_iters=1,
                                           equil_steps=1, ntimesteps=1)
