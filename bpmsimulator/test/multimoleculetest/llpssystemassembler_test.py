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
import copy
import numpy as np
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
import bpmsimulator.io.jsoninputreader as jsonreader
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
from bpmsimulator.classes.potential.onebpa.onebpanonbondedcationpipotential import (
    OnebpaNonbondedCationPiPotential,
)
import bpmsimulator.multimolecule.llpssystemassembler as llpsassember
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary, Vec3
from simtk.unit import Quantity, nanometer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class LLPSSystemAssemblerTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/onebpa/Nup49start.txt").absolute().as_posix()
        )
        self.example_json_file = (
            (parent_directory / "resources/jsonexamples/multimoleculesystem.json")
            .absolute()
            .as_posix()
        )
        self.expected_pdb = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp = (
            (parent_directory / "resources/onebpa/Nup49start.itp").absolute().as_posix()
        )
        self.example_na_file = (
            (parent_directory / "resources/threebpn/polyA10.txt").absolute().as_posix()
        )
        self.expected_na_itp = (
            (parent_directory / "resources/threebpn/polyA10_3bpn.itp")
            .absolute()
            .as_posix()
        )
        self.expected_ndx = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.ndx")
            .absolute()
            .as_posix()
        )
        self.expected_catpi_ndx = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3catpi.ndx")
            .absolute()
            .as_posix()
        )
        self.expected_forcefield_itp = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_catpi_forcefield_itp = (
            (parent_directory / "resources/onebpa/onebpacatpiforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_mixed_forcefield_itp = (
            (parent_directory / "resources/multimolecule/forcefield1bpa3bpnmerged.itp")
            .absolute()
            .as_posix()
        )
        self.expected_top = (
            (parent_directory / "resources/multimolecule/Nup49shortmulti3.top")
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
        self.actual_catpi_table = "nonbondedtable_RK_FYW.xvg"
        self.expected_protein_files = {
            "itpfiles": [self.expected_forcefield_itp, self.expected_itp],
            "ndx": self.expected_ndx,
            "pdb": self.expected_pdb,
            "top": self.expected_top,
        }
        self.actual_pdb = "multimolsystem.pdb"
        self.actual_itp = "Nup49start.itp"
        self.actual_na_itp = "polyA10.itp"
        self.actual_ndx = "system.ndx"
        self.actual_top_file = "multimolsystem.top"
        self.expected_catpi_protein_files = {
            "itpfiles": [self.expected_catpi_forcefield_itp, self.expected_itp],
            "ndx": self.expected_catpi_ndx,
            "pdb": self.expected_pdb,
            "top": self.expected_top,
        }
        self.potentials = {
            "1BPABONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "1BPAANGULAR": OnebpaAnglePotential(),
            "1BPADIHEDRAL": OnebpaDihedralPotential(),
            "NONBONDED": OnebpaNonbondedPotential(150.0, 300.0),
        }
        self.catpipotentials = {
            "1BPABONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "1BPAANGULAR": OnebpaAnglePotential(),
            "1BPADIHEDRAL": OnebpaDihedralPotential(),
            "NONBONDED": OnebpaNonbondedCationPiPotential(150.0, 300.0),
        }
        self.merged_potentials = copy.deepcopy(
            llpsassember.DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA_CATIONPI
        )
        self.expected_mixed_pdb = (
            (
                parent_directory
                / "resources/multimolecule/mixedmultiNup49short3polyA10_3.pdb"
            )
            .absolute()
            .as_posix()
        )
        self.expected_mixed_ndx = (
            (
                parent_directory
                / "resources/multimolecule/mixedmultiNup49short3polyA10_3.ndx"
            )
            .absolute()
            .as_posix()
        )
        self.expected_mixed_top = (
            (
                parent_directory
                / "resources/multimolecule/mixedmultiNup49short3polyA10_3.top"
            )
            .absolute()
            .as_posix()
        )
        self.expected_mixed_system_files = {
            "itpfiles": [
                self.expected_mixed_forcefield_itp,
                self.expected_itp,
                self.expected_na_itp,
            ],
            "ndx": self.expected_mixed_ndx,
            "pdb": self.expected_mixed_pdb,
            "top": self.expected_mixed_top,
        }
        self.mdp_files = {
            "small_EM": "small_EM.mdp",
            "small_EQ": "small_EQ.mdp",
            "small_EQ_NPT": "small_EQ_NPT.mdp",
            "large_EM": "large_EM.mdp",
            "large_EQ": "large_EQ.mdp",
        }
        self.produced_files = [
            self.actual_pdb,
            self.actual_itp,
            self.actual_na_itp,
            self.actual_ndx,
            self.actual_top_file,
            self.actual_forcefield_itp,
            self.actual_nonbonded,
            self.actual_catpi_table,
            *self.mdp_files.values(),
        ]
        self.example_protein = onebpagen.generate_protein_from_residue_list_file(
            self.example_file,
            copy.deepcopy(self.potentials),
            position_generator=onebpagen.coordgen.generate_bead_box,
        )

        self.mol_composition_information = {
            "proteins": [
                {
                    "filename": self.example_file,
                    "frequency": 3,
                }
            ],
        }
        self.expected_mol_data = [{"molecule": self.example_protein, "frequency": 3}]
        self.mol_composition_information_mixed = {
            "proteins": [
                {
                    "filename": self.example_file,
                    "frequency": 3,
                }
            ],
            "nucleic_acids": [
                {
                    "filename": self.example_na_file,
                    "frequency": 3,
                }
            ],
        }
        self.centroid_array = np.array(
            [
                [10.936345, 10.936345, 10.936345],
                [10.936345, 10.936345, 32.809034],
                [10.936345, 32.809034, 10.936345],
                [10.936345, 32.809034, 32.809034],
                [32.809034, 10.936345, 10.936345],
                [32.809034, 10.936345, 32.809034],
                [32.809034, 32.809034, 10.936345],
                [32.809034, 32.809034, 32.809034],
            ]
        )
        self.system_json = jsonreader.read_json_file(self.example_json_file)

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """

        for filename in self.produced_files:
            if os.path.isfile(filename):
                os.remove(filename)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    @patch(
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_create_multimolecule_gromacs_data_mixed(
        self, bioopenmock, sysopenmock, tabopenmock
    ):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        system_data = llpsassember.create_multimolecule_gromacs_data(
            self.mol_composition_information_mixed,
            copy.deepcopy(self.merged_potentials),
            protein_type="1BPAcatpi",
            mdpfiles=self.mdp_files,
        )
        openmm_system = system_data["system"].openmmsystem
        self.assertEqual(120, openmm_system.getNumParticles())
        self.assertEqual(5, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=14.3, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=14.3, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=14.3), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)

        expected_keys = [
            "bonded_potential_files",
            "mdp_files",
            "nonbonded_potential_file",
            "pairstable",
            "system",
            "system_inf_files",
        ]
        self.assertListEqual(expected_keys, sorted(system_data.keys()))

        self.assertIsInstance(system_data["nonbonded_potential_file"], str)
        self.assertIsInstance(system_data["pairstable"], str)
        self.assertEqual(18, len(system_data["bonded_potential_files"]))
        self.assertIsInstance(system_data["mdp_files"], dict)

        actual_sys_data = system_data["system_inf_files"]
        for file_type, actual_filename in actual_sys_data.items():
            with self.subTest(filetype=file_type):
                if file_type == "itpfiles":
                    for index, actual_file in enumerate(actual_filename):
                        with open(
                            self.expected_mixed_system_files[file_type][index], "r"
                        ) as exp_file:
                            expected_contents = exp_file.read()
                            if actual_file == self.actual_forcefield_itp:
                                sysopenmock().write.assert_any_call(expected_contents)
                            else:
                                bioopenmock().write.assert_any_call(expected_contents)

                else:
                    with open(
                        self.expected_mixed_system_files[file_type], "r"
                    ) as exp_file:
                        expected_contents = exp_file.read()
                        if actual_filename == self.actual_top_file:
                            sysopenmock().write.assert_any_call(expected_contents)
                        else:
                            bioopenmock().write.assert_any_call(expected_contents)

        with open(self.expected_nonbonded, "r") as exp_file:
            expected_contents = exp_file.read()
            tabopenmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    @patch(
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_create_multimolecule_gromacs_data_catpi(
        self, bioopenmock, sysopenmock, tabopenmock
    ):
        """Test expected information is generated.

        Returns
        -------
        None.

        """

        system_data = llpsassember.create_multimolecule_gromacs_data(
            self.mol_composition_information,
            copy.deepcopy(self.catpipotentials),
            protein_type="1BPAcatpi",
            mdpfiles=self.mdp_files,
        )

        openmm_system = system_data["system"].openmmsystem
        self.assertEqual(30, openmm_system.getNumParticles())
        self.assertEqual(3, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=12.374537920628521, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=12.374537920628521, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=12.374537920628521), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)

        expected_keys = [
            "bonded_potential_files",
            "mdp_files",
            "nonbonded_potential_file",
            "system",
            "system_inf_files",
        ]
        self.assertListEqual(expected_keys, sorted(system_data.keys()))

        self.assertIsInstance(system_data["nonbonded_potential_file"], str)
        self.assertEqual(18, len(system_data["bonded_potential_files"]))
        self.assertIsInstance(system_data["mdp_files"], dict)

        actual_protein_data = system_data["system_inf_files"]
        for file_type, actual_filename in actual_protein_data.items():
            with self.subTest(filetype=file_type):
                if file_type == "itpfiles":
                    for index, actual_file in enumerate(actual_filename):
                        with open(
                            self.expected_catpi_protein_files[file_type][index], "r"
                        ) as exp_file:
                            expected_contents = exp_file.read()
                            if actual_file == self.actual_forcefield_itp:
                                sysopenmock().write.assert_any_call(expected_contents)
                            else:
                                bioopenmock().write.assert_any_call(expected_contents)

                else:
                    with open(
                        self.expected_catpi_protein_files[file_type], "r"
                    ) as exp_file:
                        expected_contents = exp_file.read()
                        if actual_filename == self.actual_top_file:
                            sysopenmock().write.assert_any_call(expected_contents)
                        else:
                            bioopenmock().write.assert_any_call(expected_contents)

        with open(self.expected_nonbonded, "r") as exp_file:
            expected_contents = exp_file.read()
            tabopenmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    @patch(
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_create_multimolecule_gromacs_data(
        self, bioopenmock, sysopenmock, tabopenmock
    ):
        """Test expected information is generated.

        Returns
        -------
        None.

        """

        system_data = llpsassember.create_multimolecule_gromacs_data(
            self.mol_composition_information,
            copy.deepcopy(self.potentials),
            mdpfiles=self.mdp_files,
        )

        openmm_system = system_data["system"].openmmsystem
        self.assertEqual(30, openmm_system.getNumParticles())
        self.assertEqual(4, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=12.374537920628521, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=12.374537920628521, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=12.374537920628521), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)

        expected_keys = [
            "bonded_potential_files",
            "mdp_files",
            "nonbonded_potential_file",
            "system",
            "system_inf_files",
        ]
        self.assertListEqual(expected_keys, sorted(system_data.keys()))

        self.assertIsInstance(system_data["nonbonded_potential_file"], str)
        self.assertEqual(18, len(system_data["bonded_potential_files"]))
        self.assertIsInstance(system_data["mdp_files"], dict)

        actual_protein_data = system_data["system_inf_files"]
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

        with open(self.expected_nonbonded, "r") as exp_file:
            expected_contents = exp_file.read()
            tabopenmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_create_multimolecule_system_from_dict(self, bioopenmock, sysopenmock):
        """Test expected information is generated.

        Returns
        -------
        None.

        """

        system = llpsassember.create_multimolecule_system_from_dict(
            self.mol_composition_information,
            copy.deepcopy(self.potentials),
            mdpfiles=self.mdp_files,
        )
        assembled_dict = system.get_gromacs_simulation_data(self.actual_nonbonded)

        openmm_system = system.openmmsystem
        self.assertEqual(30, openmm_system.getNumParticles())
        self.assertEqual(4, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=12.374537920628521, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=12.374537920628521, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=12.374537920628521), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
        self.assertIsInstance(assembled_dict["nonbonded_potential_file"], str)
        with open(self.actual_nonbonded, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_nonbonded, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        self.assertEqual(18, len(assembled_dict["bonded_potential_files"]))
        self.assertIsInstance(assembled_dict["mdp_files"], dict)

        filename_data = system.get_filename_data()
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
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_create_multimolecule_system_from_json(self, bioopenmock, sysopenmock):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        system = llpsassember.create_multimolecule_system_from_json(
            self.example_json_file,
            copy.deepcopy(self.potentials),
            mdpfiles=self.mdp_files,
        )
        assembled_dict = system.get_gromacs_simulation_data(self.actual_nonbonded)

        openmm_system = system.openmmsystem
        self.assertEqual(30, openmm_system.getNumParticles())
        self.assertEqual(4, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=12.374537920628521, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=12.374537920628521, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=12.374537920628521), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
        self.assertIsInstance(assembled_dict["nonbonded_potential_file"], str)
        with open(self.actual_nonbonded, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_nonbonded, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        self.assertEqual(18, len(assembled_dict["bonded_potential_files"]))
        self.assertIsInstance(assembled_dict["mdp_files"], dict)

        filename_data = system.get_filename_data()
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

    def test_extract_molecules_from_system_json(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_list = [
            {
                "frequency": 3,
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
        ]

        actual_list = llpsassember.extract_molecules_from_system_json(self.system_json)
        self.assertListEqual(expected_list, actual_list)

    def test_get_gc_models_from_json(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_models = {"cgna_type": "3BPN", "protein_type": "1BPA"}
        actual_models = llpsassember.get_gc_models_from_json(self.system_json)
        self.assertDictEqual(expected_models, actual_models)

    def test_generate_molecule_array_from_json(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        (
            actual_molecules,
            starting_box_dims,
        ) = llpsassember.generate_molecule_array_from_json(
            self.system_json["molecules"], copy.deepcopy(self.potentials)
        )
        np.testing.assert_allclose(
            starting_box_dims, np.array([43.745379, 43.745379, 43.745379])
        )
        self.assertEqual(3, len(actual_molecules))
        for index, molecule in enumerate(actual_molecules):
            self.assertEqual(index, molecule.molecule_id)
            np.testing.assert_allclose(
                molecule.geometric_centroid, self.centroid_array[index]
            )

    @patch(
        "bpmsimulator.classes.system.multimoleculesystem.open", new_callable=mock_open
    )
    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_create_multimolecule_system(self, bioopenmock, sysopenmock):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        (
            actual_molecules,
            starting_box_dims,
        ) = llpsassember.generate_molecule_array_from_files(
            self.mol_composition_information, copy.deepcopy(self.potentials)
        )

        system = llpsassember.create_multimolecule_system(
            actual_molecules,
            copy.deepcopy(self.potentials),
            starting_box_dims,
            {},
            "DROPLET",
            box_padding=0.0,
        )

        assembled_dict = system.get_gromacs_simulation_data(self.actual_nonbonded)

        openmm_system = system.openmmsystem
        self.assertEqual(30, openmm_system.getNumParticles())
        self.assertEqual(4, openmm_system.getNumForces())
        expected_box_vectors = [
            Quantity(value=Vec3(x=4.37453792062852, y=0.0, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=4.37453792062852, z=0.0), unit=nanometer),
            Quantity(value=Vec3(x=0.0, y=0.0, z=4.37453792062852), unit=nanometer),
        ]
        box_vectors = openmm_system.getDefaultPeriodicBoxVectors()
        self.assertListEqual(expected_box_vectors, box_vectors)
        self.assertIsInstance(assembled_dict["nonbonded_potential_file"], str)
        with open(self.actual_nonbonded, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_nonbonded, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        self.assertEqual(18, len(assembled_dict["bonded_potential_files"]))
        self.assertIsInstance(assembled_dict["mdp_files"], dict)

        filename_data = system.get_filename_data()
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

    def test_generate_molecule_array_from_files(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        (
            actual_molecules,
            starting_box_dims,
        ) = llpsassember.generate_molecule_array_from_files(
            self.mol_composition_information, copy.deepcopy(self.potentials)
        )
        np.testing.assert_allclose(
            starting_box_dims, np.array([43.745379, 43.745379, 43.745379])
        )
        self.assertEqual(3, len(actual_molecules))
        for index, molecule in enumerate(actual_molecules):
            self.assertEqual(index, molecule.molecule_id)
            np.testing.assert_allclose(
                molecule.geometric_centroid, self.centroid_array[index]
            )

    def test_generate_molecule_array(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        actual_molecules, starting_box_dims = llpsassember.generate_molecule_array(
            self.expected_mol_data, 3, 6.0
        )
        np.testing.assert_allclose(
            starting_box_dims, np.array([43.745379, 43.745379, 43.745379])
        )
        self.assertEqual(3, len(actual_molecules))
        for index, molecule in enumerate(actual_molecules):
            self.assertEqual(index, molecule.molecule_id)
            np.testing.assert_allclose(
                molecule.geometric_centroid, self.centroid_array[index]
            )

    def test_populate_molecule_array(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        actual_molecules = llpsassember.populate_molecule_array(
            self.centroid_array, self.expected_mol_data, False
        )
        self.assertEqual(3, len(actual_molecules))
        for index, molecule in enumerate(actual_molecules):
            self.assertEqual(index, molecule.molecule_id)
            np.testing.assert_allclose(
                molecule.geometric_centroid, self.centroid_array[index]
            )

    def test_generate_molecule_ordering(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_ordering = {"Nup49start": [0, 1, 2], "EMPTY": [3, 4, 5, 6, 7]}
        actual_ordering = llpsassember.generate_grid_object_ordering(
            8, self.expected_mol_data, False
        )

        self.assertDictEqual(expected_ordering, actual_ordering)

    def test_copy_molecule_to_new_location(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        moved_molecule = llpsassember.copy_molecule_to_new_location(
            self.example_protein, 0, np.array([10.936345, 10.936345, 10.936345])
        )
        np.testing.assert_allclose(
            moved_molecule.geometric_centroid,
            np.array([10.936345, 10.936345, 10.936345]),
        )
        LOGGER.debug("bead positions")
        LOGGER.debug(moved_molecule.ordered_particle_positions)
        expected_positions = [
            np.array([6.0000002, 9.986345, 6.98726916]),
            np.array([9.29089673, 11.886345, 6.98726916]),
            np.array([12.58179327, 9.986345, 6.98726916]),
            np.array([15.8726898, 11.886345, 6.98726916]),
            np.array([15.8726898, 9.986345, 10.27816569]),
            np.array([15.8726898, 11.886345, 13.56906223]),
            np.array([12.58179327, 9.986345, 13.56906223]),
            np.array([9.29089673, 11.886345, 13.56906223]),
            np.array([6.0000002, 9.986345, 13.56906223]),
            np.array([6.0000002, 11.886345, 16.85995876]),
        ]
        np.testing.assert_allclose(
            moved_molecule.ordered_particle_positions, expected_positions
        )

    def test_generate_centroid_array(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        expected_centroid_array = self.centroid_array
        centroid_array, boxdimensions = llpsassember.generate_centroid_array(
            3, 9.8726896031426, 6.0, "cubic", 38.0
        )
        np.testing.assert_allclose(centroid_array, expected_centroid_array)
        np.testing.assert_allclose(
            boxdimensions, np.array([43.745379, 43.745379, 43.745379])
        )

    def test_largest_molecule_dimension(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        largest_dimension, longest_molecule = llpsassember.largest_molecule_dimension(
            self.expected_mol_data
        )
        self.assertAlmostEqual(9.8726896031426, largest_dimension)
        self.assertAlmostEqual(38.0, longest_molecule)

    def test_create_molecules_json(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        actual_mol_data, n_molecules = llpsassember.create_molecules_json(
            self.system_json["molecules"],
            self.potentials,
        )
        self.assertEqual(3, n_molecules)
        self.assertListEqual(self.expected_mol_data, actual_mol_data)

    def test_create_molecules(self):
        """Test expected information is generated.

        Returns
        -------
        None.

        """
        actual_mol_data, n_molecules = llpsassember.create_molecules(
            self.mol_composition_information,
            self.potentials,
        )
        self.assertEqual(3, n_molecules)
        self.assertListEqual(self.expected_mol_data, actual_mol_data)
