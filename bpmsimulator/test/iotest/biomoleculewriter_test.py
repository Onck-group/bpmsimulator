# -*- coding: utf-8 -*-
"""
Script containing test case for writing biomolecules to files.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
from unittest.mock import patch, mock_open
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
import bpmsimulator.io.biomoleculewriter as biomolwriter
import bpmsimulator.information.onebpadata as onebpadata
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

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class BiomoleculeWriterTestCase(unittest.TestCase):
    """BiomoleculeWriter test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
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
        self.expected_pdb = (
            (parent_directory / "resources/onebpa/Nup49start.pdb").absolute().as_posix()
        )
        self.expected_itp = (
            (parent_directory / "resources/onebpa/Nup49start.itp").absolute().as_posix()
        )
        self.expected_ndx_file = (
            (parent_directory / "resources/onebpa/Nup49start.ndx").absolute().as_posix()
        )
        self.potentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "COULOMB": OnebpaCoulombPotential(150.0, 300),
            "DISPERSION": OnebpaDispersionPotential(),
        }
        
        self.protein = onebpagen.generate_protein_from_json_block(
            self.input_molecule_json, self.potentials
        )
        self.actual_pdb = "output_1bpa.pdb"
        self.actual_itp = "output_1bpa.itp"
        self.actual_ndx = "output_1bpa.ndx"

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_pdb):
            os.remove(self.actual_pdb)
        if os.path.isfile(self.actual_itp):
            os.remove(self.actual_itp)
        if os.path.isfile(self.actual_ndx):
            os.remove(self.actual_ndx)

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_write_pdb_file(self, openmock):
        """Test expected file created.

        Returns
        -------
        None.

        """
        biomolwriter.write_pdb_file([self.protein], self.actual_pdb)
        with open(self.expected_pdb, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_write_itp_file(self, openmock):
        """Test expected file created.

        Returns
        -------
        None.

        """
        biomolwriter.write_itp_file(self.protein, self.actual_itp)
        with open(self.expected_itp, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.io.biomoleculewriter.open", new_callable=mock_open)
    def test_write_ndx_file(self, openmock):
        """Test expected file created.

        Returns
        -------
        None.

        """
        ndx_dict = self.protein.to_ndx()
        ndx_dict["SYSTEM"] = ndx_dict["CHAIN"]
        biomolwriter.write_ndx_file(ndx_dict, self.actual_ndx)
        with open(self.expected_ndx_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)
