# -*- coding: utf-8 -*-
"""
Script for 1BPA data tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
from unittest.mock import patch, mock_open
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBPATestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_file = (
            (parent_directory / "resources/onebpa/onebpanonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.expected_catpi_file = (
            (parent_directory / "resources/onebpa/onebpacatpinonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_filename = "nonbondedtable.xvg"

    def test_onebpa_hydrophobicity_parameters(self):
        """Test expected values returned.

        Returns
        -------
        None.

        """
        hamid_catpi = {
            "A": 0.70,
            "R": 0.005,
            "N": 0.33,
            "D": 0.005,
            "C": 0.68,
            "Q": 0.64,
            "E": 0.005,
            "G": 0.41,
            "H": 0.53,
            "I": 0.98,
            "L": 1.00,
            "K": 0.005,
            "M": 0.78,
            "F": 1.00,
            "P": 0.65,
            "S": 0.45,
            "T": 0.51,
            "W": 0.96,
            "Y": 0.82,
            "V": 0.94,
        }
        self.assertDictEqual(onebpadata.DEFAULT_HP_dict, hamid_catpi)

    def test_create_nb_forcefieldtable(self):
        """Test expected file contents are produced.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        actual_contents = onebpadata.create_nb_forcefieldtable()
        with open(self.example_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_electrostatic_nonbonded_forcefield_table(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        actual_contents = onebpadata.create_electrostatic_nonbonded_forcefield_table()
        expected_contents = """
[ nonbond_params ]
; i    j    func   C    A

E 	 E 	 1 	 5.000000E+00 	 5.000000E+00 
D 	 E 	 1 	 5.000000E+00 	 5.000000E+00 
D 	 D 	 1 	 5.000000E+00 	 5.000000E+00 
K 	 E 	 1 	 5.000000E+00 	 5.000000E+00 
K 	 D 	 1 	 5.000000E+00 	 5.000000E+00 
K 	 K 	 1 	 5.000000E+00 	 5.000000E+00 
R 	 E 	 1 	 5.000000E+00 	 5.000000E+00 
R 	 D 	 1 	 5.000000E+00 	 5.000000E+00 
R 	 K 	 1 	 5.000000E+00 	 5.000000E+00 
R 	 R 	 1 	 5.000000E+00 	 5.000000E+00 
FE 	 E 	 1 	 5.000000E+00 	 5.000000E+00 
FE 	 D 	 1 	 5.000000E+00 	 5.000000E+00 
FE 	 K 	 1 	 5.000000E+00 	 5.000000E+00 
FE 	 R 	 1 	 5.000000E+00 	 5.000000E+00 
FE 	 FE 	 1 	 5.000000E+00 	 5.000000E+00 
FD 	 E 	 1 	 5.000000E+00 	 5.000000E+00 
FD 	 D 	 1 	 5.000000E+00 	 5.000000E+00 
FD 	 K 	 1 	 5.000000E+00 	 5.000000E+00 
FD 	 R 	 1 	 5.000000E+00 	 5.000000E+00 
FD 	 FE 	 1 	 5.000000E+00 	 5.000000E+00 
FD 	 FD 	 1 	 5.000000E+00 	 5.000000E+00 
FK 	 E 	 1 	 5.000000E+00 	 5.000000E+00 
FK 	 D 	 1 	 5.000000E+00 	 5.000000E+00 
FK 	 K 	 1 	 5.000000E+00 	 5.000000E+00 
FK 	 R 	 1 	 5.000000E+00 	 5.000000E+00 
FK 	 FE 	 1 	 5.000000E+00 	 5.000000E+00 
FK 	 FD 	 1 	 5.000000E+00 	 5.000000E+00 
FK 	 FK 	 1 	 5.000000E+00 	 5.000000E+00 
FR 	 E 	 1 	 5.000000E+00 	 5.000000E+00 
FR 	 D 	 1 	 5.000000E+00 	 5.000000E+00 
FR 	 K 	 1 	 5.000000E+00 	 5.000000E+00 
FR 	 R 	 1 	 5.000000E+00 	 5.000000E+00 
FR 	 FE 	 1 	 5.000000E+00 	 5.000000E+00 
FR 	 FD 	 1 	 5.000000E+00 	 5.000000E+00 
FR 	 FK 	 1 	 5.000000E+00 	 5.000000E+00 
FR 	 FR 	 1 	 5.000000E+00 	 5.000000E+00 """
        self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_create_nonbonded_forcefield_pairs_table(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        nonbonded_interactions = {
            "KG": {"C6": 10, "C12": 10},
            "RG": {"C6": 10, "C12": 10},
            "KS": {"C6": 10, "C12": 10},
        }
        actual_contents = onebpadata.create_nonbonded_forcefield_pairs_table(
            nonbonded_interactions=nonbonded_interactions
        )
        expected_contents = """
[ nonbond_params ]
; i    j    func   C    A

K 	 G 	 1 	 1.000000E+01 	 1.000000E+01 
K 	 S 	 1 	 1.000000E+01 	 1.000000E+01 
R 	 G 	 1 	 1.000000E+01 	 1.000000E+01 """
        self.assertMultiLineEqual(expected_contents, actual_contents)

    def test_extract_beadnames(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        expected_beadnames = [
            "G",
            "K",
            "R",
            "S",
        ]
        actual_beadnames = onebpadata.extract_beadnames(["KG", "RG", "KS"])
        self.assertListEqual(expected_beadnames, actual_beadnames)

    def test_create_cat_pi_forcefieldtable(self):
        """Test expected contents are produced.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        actual_contents = onebpadata.create_cat_pi_forcefieldtable()
        expected_contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
A 	 A 	 124 	 0.000000 	 A  	 6.161381E+00  	 5.000000E+00
R 	 R 	 124 	 1.000000 	 A  	 3.257717E+00  	 5.000000E+00
N 	 N 	 124 	 0.000000 	 A  	 5.370158E+00  	 5.000000E+00
D 	 D 	 124 	 -1.000000 	 A  	 2.936019E+00  	 5.000000E+00
C 	 C 	 124 	 0.000000 	 A  	 6.134649E+00  	 5.000000E+00
Q 	 Q 	 124 	 0.000000 	 A  	 5.942480E+00  	 5.000000E+00
E 	 E 	 124 	 -1.000000 	 A  	 2.936019E+00  	 5.000000E+00
G 	 G 	 124 	 0.000000 	 A  	 5.766273E+00  	 5.000000E+00
H 	 H 	 124 	 0.000000 	 A  	 5.958563E+00  	 5.000000E+00
I 	 I 	 124 	 0.000000 	 A  	 6.480332E+00  	 5.000000E+00
L 	 L 	 124 	 0.000000 	 A  	 6.500000E+00  	 5.000000E+00
K 	 K 	 124 	 1.000000 	 A  	 3.257717E+00  	 5.000000E+00
M 	 M 	 124 	 0.000000 	 A  	 6.262209E+00  	 5.000000E+00
F 	 F 	 124 	 0.000000 	 A  	 6.500000E+00  	 5.000000E+00
P 	 P 	 124 	 0.000000 	 A  	 6.121031E+00  	 5.000000E+00
S 	 S 	 124 	 0.000000 	 A  	 5.746868E+00  	 5.000000E+00
T 	 T 	 124 	 0.000000 	 A  	 5.727085E+00  	 5.000000E+00
W 	 W 	 124 	 0.000000 	 A  	 6.450181E+00  	 5.000000E+00
Y 	 Y 	 124 	 0.000000 	 A  	 6.450181E+00  	 5.000000E+00
V 	 V 	 124 	 0.000000 	 A  	 6.439951E+00  	 5.000000E+00
FA 	 FA 	 124 	 0.000000 	 A  	 4.312967E+00  	 3.500000E+00
FR 	 FR 	 124 	 1.000000 	 A  	 2.280402E+00  	 3.500000E+00
FN 	 FN 	 124 	 0.000000 	 A  	 3.759111E+00  	 3.500000E+00
FD 	 FD 	 124 	 -1.000000 	 A  	 2.055213E+00  	 3.500000E+00
FC 	 FC 	 124 	 0.000000 	 A  	 4.294254E+00  	 3.500000E+00
FQ 	 FQ 	 124 	 0.000000 	 A  	 4.159736E+00  	 3.500000E+00
FE 	 FE 	 124 	 -1.000000 	 A  	 2.055213E+00  	 3.500000E+00
FG 	 FG 	 124 	 0.000000 	 A  	 4.036391E+00  	 3.500000E+00
FH 	 FH 	 124 	 0.000000 	 A  	 4.170994E+00  	 3.500000E+00
FI 	 FI 	 124 	 0.000000 	 A  	 4.536233E+00  	 3.500000E+00
FL 	 FL 	 124 	 0.000000 	 A  	 4.550000E+00  	 3.500000E+00
FK 	 FK 	 124 	 1.000000 	 A  	 2.280402E+00  	 3.500000E+00
FM 	 FM 	 124 	 0.000000 	 A  	 4.383546E+00  	 3.500000E+00
FF 	 FF 	 124 	 0.000000 	 A  	 4.550000E+00  	 3.500000E+00
FP 	 FP 	 124 	 0.000000 	 A  	 4.284722E+00  	 3.500000E+00
FS 	 FS 	 124 	 0.000000 	 A  	 4.022808E+00  	 3.500000E+00
FT 	 FT 	 124 	 0.000000 	 A  	 4.008959E+00  	 3.500000E+00
FW 	 FW 	 124 	 0.000000 	 A  	 4.515127E+00  	 3.500000E+00
FY 	 FY 	 124 	 0.000000 	 A  	 4.515127E+00  	 3.500000E+00
FV 	 FV 	 124 	 0.000000 	 A  	 4.507965E+00  	 3.500000E+00


[ nonbond_params ]
; i    j    func   C    A

R 	 F 	 1 	 6.300000E+00 	 6.300000E+00 
R 	 Y 	 1 	 7.000000E+00 	 7.000000E+00 
R 	 W 	 1 	 8.700000E+00 	 8.700000E+00 
R 	 FF 	 1 	 6.300000E+00 	 6.300000E+00 
R 	 FY 	 1 	 7.000000E+00 	 7.000000E+00 
R 	 FW 	 1 	 8.700000E+00 	 8.700000E+00 
K 	 F 	 1 	 3.790000E+00 	 3.790000E+00 
K 	 Y 	 1 	 5.130000E+00 	 5.130000E+00 
K 	 W 	 1 	 6.260000E+00 	 6.260000E+00 
K 	 FF 	 1 	 3.790000E+00 	 3.790000E+00 
K 	 FY 	 1 	 5.130000E+00 	 5.130000E+00 
K 	 FW 	 1 	 6.260000E+00 	 6.260000E+00 
FR 	 F 	 1 	 6.300000E+00 	 6.300000E+00 
FR 	 Y 	 1 	 7.000000E+00 	 7.000000E+00 
FR 	 W 	 1 	 8.700000E+00 	 8.700000E+00 
FR 	 FF 	 1 	 6.300000E+00 	 6.300000E+00 
FR 	 FY 	 1 	 7.000000E+00 	 7.000000E+00 
FR 	 FW 	 1 	 8.700000E+00 	 8.700000E+00 
FK 	 F 	 1 	 3.790000E+00 	 3.790000E+00 
FK 	 Y 	 1 	 5.130000E+00 	 5.130000E+00 
FK 	 W 	 1 	 6.260000E+00 	 6.260000E+00 
FK 	 FF 	 1 	 3.790000E+00 	 3.790000E+00 
FK 	 FY 	 1 	 5.130000E+00 	 5.130000E+00 
FK 	 FW 	 1 	 6.260000E+00 	 6.260000E+00 

"""
        self.assertMultiLineEqual(expected_contents, actual_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_get_nonbonded_potential_filename(self, openmock):
        """Test expected filename is returned.

        Returns
        -------
        None.

        """
        actual_filename = onebpadata.get_nonbonded_potential_filename(
            self.actual_filename, 150, 300, 0.6
        )
        self.assertEqual(actual_filename, self.actual_filename)
        openmock.assert_any_call(self.actual_filename, "w")
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_get_cationpipairpotential_filename(self, openmock):
        """Test expected filename is returned.

        Returns
        -------
        None.

        """
        actual_filename = onebpadata.get_cationpipairpotential_filename(
            self.actual_filename, 150, 300, 0.6
        )
        self.assertEqual(actual_filename, self.actual_filename)
        openmock.assert_any_call(self.actual_filename, "w")
        with open(self.expected_catpi_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    def test_get_bonded_table_filenames(self):
        """Test expected number of files are detected.

        Returns
        -------
        None.

        """
        self.assertEqual(18, len(onebpadata.get_bonded_table_filenames()))

    def test_angle_potential_filenames(self):
        """Test expected number of files detected.

        Returns
        -------
        None.

        """
        self.assertEqual(8, len(list(onebpadata.get_angle_potential_filenames())))

    def test_dihedral_potential_filenames(self):
        """Test expected number of files detected.

        Returns
        -------
        None.

        """
        self.assertEqual(10, len(list(onebpadata.get_dihedral_potential_filenames())))
