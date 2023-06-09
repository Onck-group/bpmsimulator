# -*- coding: utf-8 -*-
"""
Script containing 1BPA proteinassembler test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import pytest
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaassembler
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
from bpmsimulator.classes.simulation.periodboundary import Vec3
from simtk.unit import Quantity, nanometer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaProteinAssemblerTestCase(unittest.TestCase):
    """onebpaproteinassembler Test case"""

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
        self.expected_itp = (
            (parent_directory / "resources/onebpa/Nup49start.itp").absolute().as_posix()
        )
        self.expected_ndx = (
            (parent_directory / "resources/onebpa/Nup49start.ndx").absolute().as_posix()
        )
        self.expected_forcefield_itp = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_top = (
            (parent_directory / "resources/onebpa/Nup49start.top").absolute().as_posix()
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
        self.actual_pdb = "Nup49start.pdb"
        self.actual_itp = "Nup49start.itp"
        self.actual_ndx = "Nup49start.ndx"
        self.potentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "NONBONDED": OnebpaNonbondedPotential(150, 300),
        }
        self.input_molecule_json = {
            "mol_name": "Nup49start",
            "mol_type": "protein",
            "sequence": [
                "MET",
                "PHE",
                "GLY",
                "LEU",
                "ASN",
                "LYS",
                "ALA",
                "SER",
                "SER",
                "THR",
            ],
        }
        self.protein = (
            onebpaassembler.onebpagen.generate_protein_from_json_block(self.input_molecule_json,
                                                                       self.potentials
            )
        )
        self.actual_top_file = "nup49chain.top"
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

    def test_assemble_openmm_protein(self):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        actual_filename, system = onebpaassembler.assemble_openmm_protein(
            self.example_single_mol_json_file, self.potentials
        )
        with open(self.expected_protein_files["pdb"], "r") as exp_file:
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
        self.assertEqual(4, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=13.0, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=13.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=13.0), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)

    @patch(
        "bpmsimulator.classes.system.singlemoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_assemble_gromacs_onebpa_protein(self, bioopenmock, sysopenmock):
        """Test expected data and files produced.

        Returns
        -------
        None.

        """
        filename_data = onebpaassembler.assemble_gromacs_onebpa_protein(
            self.example_single_mol_json_file, self.potentials, top_filename="nup49chain.top"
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
        self.assertEqual(18, len(filename_data["bonded_potential_files"]))
        self.assertIsInstance(filename_data["mdp_files"], dict)

        actual_protein_data = filename_data["system_inf_files"]
        for file_type, actual_filename in actual_protein_data.items():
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

        with open(self.actual_nonbonded, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_nonbonded, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
