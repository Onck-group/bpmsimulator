# -*- coding: utf-8 -*-
"""
Script containing 3SPN nucleic acid assembler test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import bpmsimulator.singlemolecule.nucleicacidassembler as nucleicacidassembler
from bpmsimulator.classes.potential.threespn.threespnbondedpotential import (
    ThreeSPNBondedPotential,
)
from bpmsimulator.classes.potential.threespn.threespnanglepotential import (
    ThreeSPNAngulePotential,
)
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import (
    ThreeSPNDihedralPotential,
)

from bpmsimulator.classes.potential.threebpn.threebpnbondedpotential import (
    ThreebpnBondedPotential,
)
from bpmsimulator.classes.potential.threebpn.threebpnanglepotential import (
    ThreeBPNAnglePotential,
)
from bpmsimulator.classes.potential.threebpn.threebpnnonbondedpotential import (
    ThreebpnNonbondedPotential,
)
from bpmsimulator.classes.simulation.periodboundary import Vec3
from simtk.unit import Quantity, nanometer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class ThreeSPNNucleicAcidAssemblerTestCase(unittest.TestCase):
    """ThreeSPNNucleicAcidAssembler test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/threebpn/polyA10.txt").absolute().as_posix()
        )
        self.expected_pdb_3spn = (
            (parent_directory / "resources/threespn/polyA10_3spn.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp_3spn = (
            (parent_directory / "resources/threespn/polyA10_3spn.itp")
            .absolute()
            .as_posix()
        )
        self.expected_pdb_3bpn = (
            (parent_directory / "resources/threebpn/polyA10_3bpn.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp_3bpn = (
            (parent_directory / "resources/threebpn/polyA10_3bpn.itp")
            .absolute()
            .as_posix()
        )
        self.expected_ndx_3spn = (
            (parent_directory / "resources/threebpn/polyA10_3spn.ndx")
            .absolute()
            .as_posix()
        )
        self.expected_ndx_3bpn = (
            (parent_directory / "resources/threebpn/polyA10_3bpn.ndx")
            .absolute()
            .as_posix()
        )
        self.expected_forcefield_itp_3spn = (
            (parent_directory / "resources/threespn/threespnforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_forcefield_itp_3bpn = (
            (parent_directory / "resources/threebpn/threebpnforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_top = (
            (parent_directory / "resources/threebpn/polyA10.top").absolute().as_posix()
        )
        self.expected_nonbonded_3spn = (
            (parent_directory / "resources/threespn/threespnnonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.expected_nonbonded_3bpn = (
            (parent_directory / "resources/threebpn/threebpnnonbonded.xvg")
            .absolute()
            .as_posix()
        )

        self.expected_3spn_files = {
            "itpfiles": [self.expected_forcefield_itp_3spn, self.expected_itp_3spn],
            "ndx": self.expected_ndx_3spn,
            "pdb": self.expected_pdb_3spn,
            "top": self.expected_top,
        }
        self.expected_3bpn_files = {
            "itpfiles": [self.expected_forcefield_itp_3bpn, self.expected_itp_3bpn],
            "ndx": self.expected_ndx_3bpn,
            "pdb": self.expected_pdb_3bpn,
            "top": self.expected_top,
        }
        self.actual_forcefield_itp = "forcefield.itp"
        self.actual_nonbonded = "nonbondedtable.xvg"
        self.actual_pdb = "polyA10.pdb"
        self.actual_itp = "polyA10.itp"
        self.actual_ndx = "polyA10.ndx"
        self.actual_top_file = "polyA10.top"

        self.potentials_3spn = {
            "BONDING": ThreeSPNBondedPotential(),
            "ANGULAR": ThreeSPNAngulePotential(),
            "DIHEDRAL": ThreeSPNDihedralPotential(),
        }
        self.potentials_3bpn = {
            "BONDING": ThreebpnBondedPotential(),
            "ANGULAR": ThreeBPNAnglePotential(),
            "NONBONDED": ThreebpnNonbondedPotential(150, 300),
        }
        self.actual_mdp_files = {
            "EM": "EM_chain.mdp",
            "EQ": "EQ_chain.mdp",
            "MD": "MD_chain.mdp",
        }
        self.produced_files = [
            self.actual_pdb,
            self.actual_itp,
            self.actual_ndx,
            self.actual_top_file,
            self.actual_forcefield_itp,
            self.actual_nonbonded,
            *self.actual_mdp_files.values(),
        ]

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        for filename in self.produced_files:
            if os.path.isfile(filename):
                os.remove(filename)

    def test_assemble_openmm_nucleic_acid(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """

        actual_filename, system = nucleicacidassembler.assemble_openmm_nucleic_acid(
            self.example_file, self.potentials_3bpn
        )
        with open(self.expected_pdb_3bpn, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(actual_filename, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        actual_topology = system.topology
        self.assertEqual(10, len(list(actual_topology.residues())))
        self.assertEqual(30, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(29, len(list(actual_topology.bonds())))
        openmm_system = system.openmmsystem
        self.assertEqual(30, openmm_system.getNumParticles())
        self.assertEqual(2, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=14.139, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=14.139, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=14.139), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)

    @patch(
        "bpmsimulator.tablegenerators.threespnnonbondedtablegenerators.open",
        new_callable=mock_open,
    )
    @patch(
        "bpmsimulator.classes.system.singlemoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_assemble_gromacs_nucleic_acid_3spn(
        self, bioopenmock, sysopenmock, tabopenmock
    ):
        """Test expected information is generated

        Returns
        -------
        None.

        """
        filename_data = nucleicacidassembler.assemble_gromacs_nucleic_acid(
            self.example_file,
            self.potentials_3spn,
            cgna_type="3SPN",
            top_filename=self.actual_top_file,
        )
        expected_keys = [
            "bonded_potential_files",
            "mdp_files",
            "nonbonded_potential_file",
            "system",
            "system_inf_files",
        ]
        self.assertListEqual(expected_keys, sorted(filename_data.keys()))

        self.assertIsInstance(filename_data["nonbonded_potential_file"], str)
        self.assertEqual(8, len(filename_data["bonded_potential_files"]))
        self.assertIsInstance(filename_data["mdp_files"], dict)

        actual_molecule_data = filename_data["system_inf_files"]
        for file_type, actual_filename in actual_molecule_data.items():
            with self.subTest(filetype=file_type):
                if file_type == "itpfiles":
                    for index, actual_file in enumerate(actual_filename):
                        with open(
                            self.expected_3spn_files[file_type][index], "r"
                        ) as exp_file:
                            expected_contents = exp_file.read()
                            if actual_file == self.actual_forcefield_itp:
                                sysopenmock().write.assert_any_call(expected_contents)
                            else:
                                bioopenmock().write.assert_any_call(expected_contents)

                else:
                    with open(self.expected_3spn_files[file_type], "r") as exp_file:
                        expected_contents = exp_file.read()
                        if actual_filename == self.actual_top_file:
                            sysopenmock().write.assert_any_call(expected_contents)
                        else:
                            bioopenmock().write.assert_any_call(expected_contents)

        with open(self.expected_nonbonded_3spn, "r") as exp_file:
            expected_contents = exp_file.read()
            tabopenmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.tablegenerators.threebpnnonbondedpotential.open",
        new_callable=mock_open,
    )
    @patch(
        "bpmsimulator.classes.system.singlemoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_assemble_gromacs_nucleic_acid_3bpn(
        self, bioopenmock, sysopenmock, tabopenmock
    ):
        """Test expected information is generated

        Returns
        -------
        None.

        """
        filename_data = nucleicacidassembler.assemble_gromacs_nucleic_acid(
            self.example_file,
            self.potentials_3bpn,
            cgna_type="3BPN",
            top_filename=self.actual_top_file,
        )
        expected_keys = [
            "bonded_potential_files",
            "mdp_files",
            "nonbonded_potential_file",
            "pairtable",
            "system",
            "system_inf_files",
        ]
        self.assertListEqual(expected_keys, sorted(filename_data.keys()))

        self.assertIsInstance(filename_data["nonbonded_potential_file"], str)
        self.assertIsInstance(filename_data["pairtable"], str)
        self.assertEqual(0, len(filename_data["bonded_potential_files"]))
        self.assertIsInstance(filename_data["mdp_files"], dict)

        actual_molecule_data = filename_data["system_inf_files"]
        for file_type, actual_filename in actual_molecule_data.items():
            with self.subTest(filetype=file_type):
                if file_type == "itpfiles":
                    for index, actual_file in enumerate(actual_filename):
                        with open(
                            self.expected_3bpn_files[file_type][index], "r"
                        ) as exp_file:
                            expected_contents = exp_file.read()
                            if actual_file == self.actual_forcefield_itp:
                                sysopenmock().write.assert_any_call(expected_contents)
                            else:
                                bioopenmock().write.assert_any_call(expected_contents)

                else:
                    with open(self.expected_3bpn_files[file_type], "r") as exp_file:
                        expected_contents = exp_file.read()
                        if actual_filename == self.actual_top_file:
                            sysopenmock().write.assert_any_call(expected_contents)
                        else:
                            bioopenmock().write.assert_any_call(expected_contents)

        with open(self.expected_nonbonded_3bpn, "r") as exp_file:
            expected_contents = exp_file.read()
            tabopenmock().write.assert_any_call(expected_contents)

    def test_get_coordgen_method(self):
        """Test expected method is returned.

        Returns
        -------
        None.

        """
        self.assertEqual(
            "generate_nucleic_acid_bead_chain",
            nucleicacidassembler.get_coordgen_method(coordgen="ladder").__name__,
        )
        self.assertEqual(
            "generate_nucleic_acid_bead_helix",
            nucleicacidassembler.get_coordgen_method().__name__,
        )
