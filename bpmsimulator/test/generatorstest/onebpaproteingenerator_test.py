# -*- coding: utf-8 -*-
"""
Script containing OnebpaProtein generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import networkx as nx
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
# from bpmsimulator.classes.molecule.onebpamultidomaincationpiprotein import OneBPAMultiDomainProtein, OneBPAMultiDomainCationPiProtein
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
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
from bpmsimulator.classes.potential.onebpa.onebpacationpitpotential import (
    OnebpaCationPiPotential,
)
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBpaProteinGeneratorTestCase(unittest.TestCase):
    """OneBpaProteinGenerator Test Case."""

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
        self.expected_pdb_contents = """ATOM      1  M   MET A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2  F   PHE A   2       3.800   0.000   0.000  1.00  0.00
ATOM      3  G   GLY A   3       5.700   3.291   0.000  1.00  0.00
ATOM      4  L   LEU A   4       3.800   6.582   0.000  1.00  0.00
ATOM      5  N   ASN A   5       0.000   6.582   0.000  1.00  0.00
ATOM      6  K   LYS A   6      -1.900   3.291   0.000  1.00  0.00
ATOM      7  A   ALA A   7       0.000   0.000   5.000  1.00  0.00
ATOM      8  S   SER A   8       3.800   0.000   5.000  1.00  0.00
ATOM      9  S   SER A   9       5.700   3.291   5.000  1.00  0.00
ATOM     10  T   THR A  10       3.800   6.582   5.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5
CONECT    5    6
CONECT    6    7
CONECT    7    8
CONECT    8    9
CONECT    9   10
TER
"""
        self.expected_itp = (
            (parent_directory / "resources/onebpa/Nup49start.itp").absolute().as_posix()
        )
        self.expected_atomic_pdb = (
            (parent_directory / "resources/exampleatomicproteinstructure.pdb")
            .absolute()
            .as_posix()
        )
        self.example_cg_protein = (
            (parent_directory / "resources/examplecgprotein.pdb")
            .absolute()
            .as_posix()
        )
        self.cg_protein_json = {
            "pdb_contents": self.read_file(self.example_cg_protein),
            "domain_data": {"IDR":{"start":1, "end":5,
                                "segid":"A"},
                         "FOLDED":{"start":6, "end":10,
                                             "segid":"A",
                                             "is_folded":True}},
            "domain_connections": {("IDR", "FOLDED"):[4,5]}, #needs to use python indexing
            "mol_name": "chimera",
            "mol_type": "protein",
            "pdb_type": "CG",
            
            }
        self.expected_pdb_1bpa_folded = (
            (parent_directory / "resources/onebpa/hairpin_1bpa.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp_1bpa_folded = (
            (parent_directory / "resources/onebpa/hairpin_1bpa.itp")
            .absolute()
            .as_posix()
        )
        self.expected_itp_cg = (
            (parent_directory / "resources/onebpa/chimera_1bpa.itp")
            .absolute()
            .as_posix()
        )
        self.expected_pdb_cg = (
            (parent_directory / "resources/onebpa/chimera_1bpa.pdb")
            .absolute()
            .as_posix()
        )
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
        self.name, self.residue_list = onebpagen.proteinreader.read_residue_list_file(
            self.example_file
        )
        self.potentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "COULOMB": OnebpaCoulombPotential(150.0, 300),
            "DISPERSION": OnebpaDispersionPotential(),
        }
        self.catpipotentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "COULOMB": OnebpaCoulombPotential(150.0, 300),
            "DISPERSION": OnebpaDispersionPotential(),
            "CATIONPI": OnebpaCationPiPotential(),
        }

    def read_file(self, filename):
        ""
        with open(filename, "r") as filein:
            contents = filein.read()
            return contents
    def get_atomic_pdb_coordinates(self, filename):
        """

        Parameters
        ----------
        filename : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
        with open(filename, "r") as fileinput:
            return fileinput.read()

    def test_generate_protein_from_json_block(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_json_block(
            self.input_molecule_json, self.potentials
        )
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_protein.to_itp(actual_protein.name)
            )

    def test_generate_protein_from_residue_list_file(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_residue_list_file(
            self.example_file, self.potentials
        )
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_protein.to_itp(actual_protein.name)
            )

    def test_generate_protein_from_atomic_structure(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        atomic_pdb_contents = self.get_atomic_pdb_coordinates(self.expected_atomic_pdb)
        actual_molecule = onebpagen.generate_protein_from_atomic_structure(
            "Hairpintest", self.catpipotentials, atomic_pdb_contents
        )
        with open(self.expected_pdb_1bpa_folded, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_1bpa_folded, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )
    def test_generate_protein_from_cg_structure(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        
        actual_molecule = onebpagen.generate_protein_from_cg_structure("chimera", self.catpipotentials,
                                                                       self.cg_protein_json)
        with open(self.expected_pdb_cg, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_cg, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )
        
    def test_generate_cationpi_protein_from_residue_list(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_cationpi_protein_from_residue_list(
            self.name,
            self.residue_list,
            self.potentials,
            position_generator=onebpagen.coordgen.generate_bead_coil,
        )
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_protein.to_itp(actual_protein.name)
            )
        expected_ndx_contents = {
            "CHAIN": ["1", "3", "4", "5", "7", "8", "9", "10"],
            "FYW": ["2"],
            "MOLECULE": [
                "1",
                "2",
                "3",
                "4",
                "5",
                "6",
                "7",
                "8",
                "9",
                "10",
            ],
            "RK": ["6"],
        }
        self.assertDictEqual(expected_ndx_contents, actual_protein.to_ndx())

    def test_generate_protein_from_residue_list(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_residue_list(
            self.name,
            self.residue_list,
            self.potentials,
            position_generator=onebpagen.coordgen.generate_bead_coil,
        )
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_protein.to_itp(actual_protein.name)
            )

    def test_create_monomers(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_monomers = {
            0: OnebpaMonomer("MET", [0.0, 0.0, 0.0], 0, 1),
            1: OnebpaMonomer("PHE", [3.800, 0.0, 0.0], 1, 2),
            2: OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 2, 3),
            3: OnebpaMonomer("LEU", [3.800, 6.582, 0.0], 3, 4),
            4: OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 4, 5),
        }
        input_positions = onebpagen.coordgen.generate_bead_coil(5)
        input_residues = ["MET", "PHE", "GLY", "LEU", "ASN"]
        actual_monomers = onebpagen.create_monomers(input_residues, input_positions)
        self.assertDictEqual(expected_monomers, actual_monomers)
