# -*- coding: utf-8 -*-
"""
Script containing MultiMoleculeSystem test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import copy
import numpy as np
from simtk.unit import Quantity, nanometer
from simtk import unit
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.onebpaprotein import OnebpaProtein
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
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary, Vec3
from bpmsimulator.classes.system.multimoleculesystem import MultiMoleculeSystem

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class MultiMoleculeSystemTestCase(unittest.TestCase):
    """SingleMoleculeSystem Test case"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[2]
        self.expected_pdb = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp = (
            (parent_directory / "resources/onebpa/Nup49short.itp").absolute().as_posix()
        )
        self.expected_ndx = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti.ndx")
            .absolute()
            .as_posix()
        )
        self.expected_forcefield_itp = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_top = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti.top")
            .absolute()
            .as_posix()
        )
        self.expected_nonbonded = (
            (parent_directory / "resources/onebpa/onebpanonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_forcefield_itp = "forcefield.itp"
        self.actual_nonbonded = "nonbondedtable.xvg"
        self.expected_protein_files = {
            "itpfiles": [self.expected_forcefield_itp, self.expected_itp],
            "ndx": self.expected_ndx,
            "pdb": self.expected_pdb,
            "top": self.expected_top,
        }
        self.actual_pdb = "multimolsystem.pdb"
        self.actual_itp = "Nup49.itp"
        self.actual_ndx = "system.ndx"
        self.actual_top_file = "multimolsystem.top"
        self.monomers = {
            0: OnebpaMonomer("MET", [0.0, 0.0, 0.0], 0, 1),
            1: OnebpaMonomer("PHE", [3.800, 0.0, 0.0], 1, 2),
            2: OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 2, 3),
            3: OnebpaMonomer("LEU", [3.800, 6.582, 0.0], 3, 4),
            4: OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 4, 5),
        }
        self.bondmap = BondMap({0: {1: {}}, 1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {}})
        self.potentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "NONBONDED": OnebpaNonbondedPotential(150.0, 300.0),
        }
        self.protein = OnebpaProtein(
            "Nup49",
            monomers=self.monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        translated_protein = self.protein.translate([0.0, 0.0, 10.0])

        self.protein2 = translated_protein.create_copy(bead_id_start=5, molecule_id=1)
        LOGGER.info("Protein2 Molecule ID: %d", self.protein2.molecule_id)
        self.periodic_boundaryconditions = PeriodicBoundary(
            Vec3(11.0, 0.0, 0.0),
            Vec3(0.0, 11.0, 0.0),
            Vec3(0.0, 0.0, 11.0),
            unit=unit.nanometer,
        )

        self.system = MultiMoleculeSystem.from_box_length(
            potentials=self.potentials, molecules=[self.protein, self.protein2]
        )
        self.produced_files = [
            self.actual_pdb,
            self.actual_itp,
            self.actual_ndx,
            self.actual_top_file,
            self.actual_forcefield_itp,
            self.actual_nonbonded,
        ]

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.system
        for filename in self.produced_files:
            if os.path.isfile(filename):
                os.remove(filename)

    def test_molecules(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(2, len(self.system.molecules))

    def test_add_molecules(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(2, len(self.system.molecules))

    def test_add_molecule(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(2, len(self.system.molecules))

    def test_periodic_boundaryconditions(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(
            self.periodic_boundaryconditions,
            self.system.periodic_boundaryconditions.get_initial_pbcs(),
        )

    def test_forces(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.system.forces.items():
            self.assertDictEqual(
                self.potentials[pot_type].serialize(), potential.serialize()
            )

    def test_bead_end_index(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(9, self.system.bead_end_index)

    def test_positions(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """

        expected_positions = {
            0: [0.0, 0.0, 0.0],
            1: [3.800, 0.0, 0.0],
            2: [5.700, 3.291, 0.0],
            3: [3.800, 6.582, 0.0],
            4: [0.0, 6.582, 0.0],
            5: [0.0, 0.0, 10.0],
            6: [3.800, 0.0, 10.0],
            7: [5.700, 3.291, 10.0],
            8: [3.800, 6.582, 10.0],
            9: [0.0, 6.582, 10.0],
        }
        actual_positions = self.system.positions
        LOGGER.info("Positions: %s", actual_positions)
        for bead_id, bead_position in actual_positions.items():
            with self.subTest(bead_id=bead_id):
                np.testing.assert_allclose(bead_position, expected_positions[bead_id])

    def test_ordered_positions(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        expected_positions = [
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=0.0), unit=unit.nanometer),
            unit.Quantity(value=Vec3(x=0.38, y=0.0, z=0.0), unit=unit.nanometer),
            unit.Quantity(
                value=Vec3(x=0.5700000000000001, y=0.3291, z=0.0), unit=unit.nanometer
            ),
            unit.Quantity(value=Vec3(x=0.38, y=0.6582, z=0.0), unit=unit.nanometer),
            unit.Quantity(value=Vec3(x=0.0, y=0.6582, z=0.0), unit=unit.nanometer),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=1.0), unit=unit.nanometer),
            unit.Quantity(value=Vec3(x=0.38, y=0.0, z=1.0), unit=unit.nanometer),
            unit.Quantity(
                value=Vec3(x=0.5700000000000001, y=0.3291, z=1.0), unit=unit.nanometer
            ),
            unit.Quantity(value=Vec3(x=0.38, y=0.6582, z=1.0), unit=unit.nanometer),
            unit.Quantity(value=Vec3(x=0.0, y=0.6582, z=1.0), unit=unit.nanometer),
        ]
        actual_positions = self.system.ordered_positions
        self.assertListEqual(actual_positions, expected_positions)

    def test_number_of_molecules(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(2, self.system.number_of_molecules)

    def test_molecule_frequency(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual({"Nup49": 2}, self.system.molecule_frequency)

    def test_number_of_beads(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(10, self.system.number_of_beads)

    def test_topology(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_topology = self.system.topology
        self.assertEqual(10, len(list(actual_topology.residues())))
        self.assertEqual(10, len(list(actual_topology.atoms())))
        self.assertEqual(2, len(list(actual_topology.chains())))
        self.assertEqual(8, len(list(actual_topology.bonds())))

    def test_openmmsystem(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        openmm_system = self.system.openmmsystem
        self.assertEqual(10, openmm_system.getNumParticles())
        self.assertEqual(4, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=11.0, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=11.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=11.0), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)

    def test__molecule_types(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        expected_types = {OnebpaProtein}
        self.assertSetEqual(expected_types, self.system._molecule_types())

    @patch(
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    def test_create_top_file(self, openmock):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_top_file = self.system.create_top_file(
            itpfiles=[self.actual_forcefield_itp, self.actual_itp],
            mol_frequencies={"Nup49": 2},
        )
        self.assertEqual(self.actual_top_file, actual_top_file)
        with open(self.expected_top, "r") as exp_top:
            expected_contents = exp_top.read()
            openmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_create_system_pdb_file(self, openmock):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        pdb_file = self.system.create_system_pdb_file()
        self.assertEqual(self.actual_pdb, pdb_file)
        with open(self.expected_pdb, "r") as exp_itp:
            expected_contents = exp_itp.read()
            openmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_create_system_ndx_file(self, openmock):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        ndx_file = self.system.create_system_ndx_file()
        self.assertEqual(self.actual_ndx, ndx_file)
        with open(self.expected_ndx, "r") as exp_itp:
            expected_contents = exp_itp.read()
            openmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_component_itp_filenames(self, openmock):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        itp_files, mol_frequency = self.system.component_itp_filenames()
        self.assertEqual(1, len(itp_files))
        self.assertDictEqual({"Nup49": 2}, mol_frequency)
        protein_itp_file = itp_files[0]
        self.assertEqual(self.actual_itp, protein_itp_file)
        with open(self.expected_itp, "r") as exp_itp:
            expected_contents = exp_itp.read()
            openmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    def test_bead_itp_filename(self, openmock):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        bead_itp_file = self.system.bead_itp_filename(self.actual_forcefield_itp)
        self.assertEqual(self.actual_forcefield_itp, bead_itp_file)
        with open(self.expected_forcefield_itp, "r") as exp_itp:
            expected_contents = exp_itp.read()
            openmock().write.assert_any_call(expected_contents)

    def test_mdpfiles(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertIsInstance(self.system.mdpfiles, dict)

    def test_tabulated_bonded_potentials(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.assertEqual(18, len(self.system.tabulated_bonded_potentials()))

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_tabulated_nonbonded_potentials(self, openmock):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        self.system.tabulated_nonbonded_potentials(self.actual_nonbonded)
        with open(self.expected_nonbonded, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_get_filename_data(self, bioopenmock, sysopenmock):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        filename_data = self.system.get_filename_data()
        for file_type, actual_filename in filename_data.items():
            with self.subTest(filetype=file_type):
                if file_type == "itpfiles":
                    for index, actual_file in enumerate(actual_filename):
                        with open(
                            self.expected_protein_files[file_type][index], "r"
                        ) as exp_file:
                            expected_contents = exp_file.read()
                            if actual_file == self.actual_forcefield_itp:
                                sysopenmock().write.assert_any_call(expected_contents)
                            else:
                                bioopenmock().write.assert_any_call(expected_contents)
                else:
                    with open(self.expected_protein_files[file_type], "r") as exp_file:
                        expected_contents = exp_file.read()
                        if actual_filename == self.actual_top_file:
                            sysopenmock().write.assert_any_call(expected_contents)
                        else:
                            bioopenmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_get_gromacs_simulation_data(self, openmock):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        assembled_dict = self.system.get_gromacs_simulation_data(self.actual_nonbonded)
        self.assertIsInstance(assembled_dict["nonbonded_potential_file"], str)
        with open(self.expected_nonbonded, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)
        self.assertEqual(18, len(assembled_dict["bonded_potential_files"]))
        self.assertIsInstance(assembled_dict["mdp_files"], dict)
