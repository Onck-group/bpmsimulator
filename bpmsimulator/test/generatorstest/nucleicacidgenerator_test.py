# -*- coding: utf-8 -*-
"""
Script containing NucleicAcid generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import numpy as np
import bpmsimulator.generators.nucleicacidgenerator as nacidgen
from bpmsimulator.generators.coordinategenerator import generate_nucleic_acid_bead_helix
from bpmsimulator.classes.molecule.threespnnucleicacid import ThreeSPNNucleicAcid
from bpmsimulator.classes.monomer.threespnmonomer import ThreespnMonomer
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.potential.threespn.threespnbondedpotential import (
    ThreeSPNBondedPotential,
)
from bpmsimulator.classes.potential.threespn.threespnanglepotential import (
    ThreeSPNAngulePotential,
)
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import (
    ThreeSPNDihedralPotential,
)
from bpmsimulator.classes.molecule.threebpnnucleicacid import ThreeBPNNucleicAcid
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
from bpmsimulator.classes.potential.threebpn.threebpnbondedpotential import (
    ThreebpnBondedPotential,
)
from bpmsimulator.classes.potential.threebpn.threebpnanglepotential import (
    ThreeBPNAnglePotential,
)
from bpmsimulator.classes.potential.threebpn.threebpnnonbondedpotential import (
    ThreebpnNonbondedPotential,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class NucleicAcidGeneratorTestCase(unittest.TestCase):
    """NucleicAcidGenerator test case."""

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
        self.expected_pdb_3bpn = (
            (parent_directory / "resources/threebpn/polyA10_3bpn.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp_3spn = (
            (parent_directory / "resources/threespn/polyA10_3spn.itp")
            .absolute()
            .as_posix()
        )
        self.expected_itp_3bpn = (
            (parent_directory / "resources/threebpn/polyA10_3bpn.itp")
            .absolute()
            .as_posix()
        )
        self.expected_atomic_pdb = (
            (parent_directory / "resources/exampleatomicrna.pdb").absolute().as_posix()
        )
        self.expected_atomic_pdb_ptm = (
            (parent_directory / "resources/threebpn/modifiedbasetest.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_pdb_3bpn_folded = (
            (parent_directory / "resources/threebpn/hairpin_3bpn.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp_3bpn_folded = (
            (parent_directory / "resources/threebpn/hairpin_3bpn.itp")
            .absolute()
            .as_posix()
        )
        self.expected_pdb_3bpn_folded_modified = (
            (parent_directory / "resources/threebpn/modifiedbase_3bpn.pdb")
            .absolute()
            .as_posix()
        )
        self.expected_itp_3bpn_folded_modified = (
            (parent_directory / "resources/threebpn/modifiedbase_3bpn.itp")
            .absolute()
            .as_posix()
        )
        self.base_list = ["A"] * 10
        self.coord_arrays = [
            np.array(
                [[0.0, 0.0, 2 * 7.8], [0.0, 0.0, 3.9 + 2 * 7.8], [4.5, 0.0, 2 * 7.8]]
            ),
            np.array(
                [[0.0, 0.0, 1 * 7.8], [0.0, 0.0, 3.9 + 1 * 7.8], [4.5, 0.0, 1 * 7.8]]
            ),
            np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 3.9], [4.5, 0.0, 0.0]]),
        ]

        self.monomers = {
            0: ThreespnMonomer.from_position_array("A", self.coord_arrays[0], 0),
            1: ThreespnMonomer.from_position_array(
                "A", self.coord_arrays[1], 1, bead_start_index=3
            ),
            2: ThreespnMonomer.from_position_array(
                "A", self.coord_arrays[2], 2, bead_start_index=6
            ),
        }
        self.input_molecule_json = {
            "mol_name": "polyA10",
            "mol_type": "nucleic_acid",
            "sequence": self.base_list,
        }
        self.potentials_3spn = {
            "BONDING": ThreeSPNBondedPotential(),
            "ANGULAR": ThreeSPNAngulePotential(),
            "DIHEDRAL": ThreeSPNDihedralPotential(),
        }
        self.potentials_3bpn = {
            "BONDING": ThreebpnBondedPotential(),
            "ANGULAR": ThreeBPNAnglePotential(),
            "NONBONDED": ThreebpnNonbondedPotential(150, 300, sigmoidal=False),
        }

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

    def test_generate_nucleic_acid_from_json_block(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_molecule = nacidgen.generate_nucleic_acid_from_json_block(
            self.input_molecule_json, self.potentials_3bpn, cgna_type="3BPN"
        )
        with open(self.expected_pdb_3bpn, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3bpn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )

    def test_generate_nucleic_acid_from_atomic_structure(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        atomic_pdb_contents = self.get_atomic_pdb_coordinates(self.expected_atomic_pdb)
        actual_molecule = nacidgen.generate_nucleic_acid_from_atomic_structure(
            "Hairpintest", self.potentials_3bpn, atomic_pdb_contents
        )
        with open(self.expected_pdb_3bpn_folded, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3bpn_folded, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )

    def test_generate_nucleic_acid_from_atomic_structure_modified_base(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        atomic_pdb_contents = self.get_atomic_pdb_coordinates(
            self.expected_atomic_pdb_ptm
        )
        actual_molecule = nacidgen.generate_nucleic_acid_from_atomic_structure(
            "PTMtest", self.potentials_3bpn, atomic_pdb_contents
        )
        with open(self.expected_pdb_3bpn_folded_modified, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3bpn_folded_modified, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )

    def test_generate_nucleic_acid_from_file(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_molecule = nacidgen.generate_nucleic_acid_from_file(
            self.example_file, self.potentials_3spn, cgna_type="3SPN"
        )
        with open(self.expected_pdb_3spn, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3spn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )
        actual_molecule = nacidgen.generate_nucleic_acid_from_file(
            self.example_file, self.potentials_3bpn, cgna_type="3BPN"
        )
        with open(self.expected_pdb_3bpn, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3bpn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )

    def test_generate_nucleic_acid_from_base_list(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_molecule = nacidgen.generate_nucleic_acid_from_base_list(
            "polyA10",
            self.base_list,
            self.potentials_3spn,
            generate_nucleic_acid_bead_helix,
            cg_type="3SPN",
        )
        with open(self.expected_pdb_3spn, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3spn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )
        actual_molecule = nacidgen.generate_nucleic_acid_from_base_list(
            "polyA10",
            self.base_list,
            self.potentials_3bpn,
            generate_nucleic_acid_bead_helix,
            cg_type="3BPN",
        )
        with open(self.expected_pdb_3bpn, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.readlines()
            expected_pdb_contents = "".join(expected_pdb_contents[2:-1])
            self.assertMultiLineEqual(expected_pdb_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3bpn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(
                expected_itp_contents, actual_molecule.to_itp(actual_molecule.name)
            )

    def test_create_monomers(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_monomers = nacidgen.create_monomers(
            ["A", "A", "A"], self.coord_arrays, "3SPN"
        )
        self.assertEqual(self.monomers, actual_monomers)
