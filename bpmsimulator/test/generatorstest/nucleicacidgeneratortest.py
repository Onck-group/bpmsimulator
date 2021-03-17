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
from bpmsimulator.generators.coordinategenerator import generate_nucleic_acid_bead_chain
from bpmsimulator.classes.molecule.threespnnucleicacid import ThreeSPNNucleicAcid
from bpmsimulator.classes.monomer.threespnmonomer import ThreespnMonomer
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.potential.threespn.threespnbondedpotential import ThreeSPNBondedPotential
from bpmsimulator.classes.potential.threespn.threespnanglepotential import ThreeSPNAngulePotential
from bpmsimulator.classes.potential.threespn.threespndihedralpotential import ThreeSPNDihedralPotential
from bpmsimulator.classes.molecule.threebpnnucleicacid import ThreeBPNNucleicAcid
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
from bpmsimulator.classes.potential.threebpn.threebpnbondedpotential import ThreebpnBondedPotential
from bpmsimulator.classes.potential.threebpn.threebpnanglepotential import ThreeBPNAnglePotential
from bpmsimulator.classes.potential.threebpn.threebpncoulombpotential import ThreebpnCoulombPotential
from bpmsimulator.classes.potential.threebpn.threebpndispersionpotential import ThreebpnDispersionPotential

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
        self.example_file = (parent_directory / "resources/polyA10.txt").absolute().as_posix()
        self.expected_pdb_3spn_contents = """ATOM      1  P   A       0       0.000   0.000  70.200  1.00  0.00
ATOM      2  S   A       0       0.000   0.000  74.100  1.00  0.00
ATOM      3  A   A       0       4.500   0.000  70.200  1.00  0.00
ATOM      4  P   A       1       0.000   0.000  62.400  1.00  0.00
ATOM      5  S   A       1       0.000   0.000  66.300  1.00  0.00
ATOM      6  A   A       1       4.500   0.000  62.400  1.00  0.00
ATOM      7  P   A       2       0.000   0.000  54.600  1.00  0.00
ATOM      8  S   A       2       0.000   0.000  58.500  1.00  0.00
ATOM      9  A   A       2       4.500   0.000  54.600  1.00  0.00
ATOM     10  P   A       3       0.000   0.000  46.800  1.00  0.00
ATOM     11  S   A       3       0.000   0.000  50.700  1.00  0.00
ATOM     12  A   A       3       4.500   0.000  46.800  1.00  0.00
ATOM     13  P   A       4       0.000   0.000  39.000  1.00  0.00
ATOM     14  S   A       4       0.000   0.000  42.900  1.00  0.00
ATOM     15  A   A       4       4.500   0.000  39.000  1.00  0.00
ATOM     16  P   A       5       0.000   0.000  31.200  1.00  0.00
ATOM     17  S   A       5       0.000   0.000  35.100  1.00  0.00
ATOM     18  A   A       5       4.500   0.000  31.200  1.00  0.00
ATOM     19  P   A       6       0.000   0.000  23.400  1.00  0.00
ATOM     20  S   A       6       0.000   0.000  27.300  1.00  0.00
ATOM     21  A   A       6       4.500   0.000  23.400  1.00  0.00
ATOM     22  P   A       7       0.000   0.000  15.600  1.00  0.00
ATOM     23  S   A       7       0.000   0.000  19.500  1.00  0.00
ATOM     24  A   A       7       4.500   0.000  15.600  1.00  0.00
ATOM     25  P   A       8       0.000   0.000   7.800  1.00  0.00
ATOM     26  S   A       8       0.000   0.000  11.700  1.00  0.00
ATOM     27  A   A       8       4.500   0.000   7.800  1.00  0.00
ATOM     28  P   A       9       0.000   0.000   0.000  1.00  0.00
ATOM     29  S   A       9       0.000   0.000   3.900  1.00  0.00
ATOM     30  A   A       9       4.500   0.000   0.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    2    4
CONECT    4    5
CONECT    5    6
CONECT    5    7
CONECT    7    8
CONECT    8    9
CONECT    8   10
CONECT   10   11
CONECT   11   12
CONECT   11   13
CONECT   13   14
CONECT   14   15
CONECT   14   16
CONECT   16   17
CONECT   17   18
CONECT   17   19
CONECT   19   20
CONECT   20   21
CONECT   20   22
CONECT   22   23
CONECT   23   25
CONECT   23   24
CONECT   25   26
CONECT   26   27
CONECT   26   28
CONECT   28   29
CONECT   29   30
TER
"""
        self.expected_pdb_3bpn_contents = """ATOM      1  NP  A       0       0.000   0.000  70.200  1.00  0.00
ATOM      2  NR  A       0       0.000   0.000  74.100  1.00  0.00
ATOM      3  NA  A       0       4.500   0.000  70.200  1.00  0.00
ATOM      4  NP  A       1       0.000   0.000  62.400  1.00  0.00
ATOM      5  NR  A       1       0.000   0.000  66.300  1.00  0.00
ATOM      6  NA  A       1       4.500   0.000  62.400  1.00  0.00
ATOM      7  NP  A       2       0.000   0.000  54.600  1.00  0.00
ATOM      8  NR  A       2       0.000   0.000  58.500  1.00  0.00
ATOM      9  NA  A       2       4.500   0.000  54.600  1.00  0.00
ATOM     10  NP  A       3       0.000   0.000  46.800  1.00  0.00
ATOM     11  NR  A       3       0.000   0.000  50.700  1.00  0.00
ATOM     12  NA  A       3       4.500   0.000  46.800  1.00  0.00
ATOM     13  NP  A       4       0.000   0.000  39.000  1.00  0.00
ATOM     14  NR  A       4       0.000   0.000  42.900  1.00  0.00
ATOM     15  NA  A       4       4.500   0.000  39.000  1.00  0.00
ATOM     16  NP  A       5       0.000   0.000  31.200  1.00  0.00
ATOM     17  NR  A       5       0.000   0.000  35.100  1.00  0.00
ATOM     18  NA  A       5       4.500   0.000  31.200  1.00  0.00
ATOM     19  NP  A       6       0.000   0.000  23.400  1.00  0.00
ATOM     20  NR  A       6       0.000   0.000  27.300  1.00  0.00
ATOM     21  NA  A       6       4.500   0.000  23.400  1.00  0.00
ATOM     22  NP  A       7       0.000   0.000  15.600  1.00  0.00
ATOM     23  NR  A       7       0.000   0.000  19.500  1.00  0.00
ATOM     24  NA  A       7       4.500   0.000  15.600  1.00  0.00
ATOM     25  NP  A       8       0.000   0.000   7.800  1.00  0.00
ATOM     26  NR  A       8       0.000   0.000  11.700  1.00  0.00
ATOM     27  NA  A       8       4.500   0.000   7.800  1.00  0.00
ATOM     28  NP  A       9       0.000   0.000   0.000  1.00  0.00
ATOM     29  NR  A       9       0.000   0.000   3.900  1.00  0.00
ATOM     30  NA  A       9       4.500   0.000   0.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    2    4
CONECT    4    5
CONECT    5    6
CONECT    5    7
CONECT    7    8
CONECT    8    9
CONECT    8   10
CONECT   10   11
CONECT   11   12
CONECT   11   13
CONECT   13   14
CONECT   14   15
CONECT   14   16
CONECT   16   17
CONECT   17   18
CONECT   17   19
CONECT   19   20
CONECT   20   21
CONECT   20   22
CONECT   22   23
CONECT   23   25
CONECT   23   24
CONECT   25   26
CONECT   26   27
CONECT   26   28
CONECT   28   29
CONECT   29   30
TER
"""
        self.expected_itp_3spn = (parent_directory / "resources/polyA10_3spn.itp").absolute().as_posix()
        self.expected_itp_3bpn = (parent_directory / "resources/polyA10_3bpn.itp").absolute().as_posix()
        self.base_list = ["A"]*10
        self.coord_arrays = [np.array([[0.0,0.0,2*7.8],
                                  [0.0,0.0, 3.9+2*7.8],
                                  [4.5,0.0,2*7.8]]),
                           np.array([[0.0,0.0,1*7.8],
                                  [0.0,0.0, 3.9+1*7.8],
                                  [4.5,0.0,1*7.8]]),
                           np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]]),
                           ]
        
        self.monomers = {0:ThreespnMonomer.from_position_array("A", self.coord_arrays[0], 0),
                         1:ThreespnMonomer.from_position_array("A", self.coord_arrays[1], 1, bead_start_index=3),
                         2:ThreespnMonomer.from_position_array("A", self.coord_arrays[2], 2, bead_start_index=6)}
        self.potentials_3spn = {"BONDING":ThreeSPNBondedPotential(),
                           "ANGULAR":ThreeSPNAngulePotential(),
                           "DIHEDRAL":ThreeSPNDihedralPotential()
                           }
        self.potentials_3bpn = {"BONDING":ThreebpnBondedPotential(),
                           "ANGULAR":ThreeBPNAnglePotential(),
                           "COULOMB":ThreebpnCoulombPotential(150, 300),
                           "DISPERSION":ThreebpnDispersionPotential(),
                           }
    def test_generate_nucleic_acid_from_file(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_molecule = nacidgen.generate_nucleic_acid_from_file(self.example_file, self.potentials_3spn, cgna_type="3SPN")
        self.assertMultiLineEqual(self.expected_pdb_3spn_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3spn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_molecule.to_itp(actual_molecule.name))
        actual_molecule = nacidgen.generate_nucleic_acid_from_file(self.example_file, self.potentials_3bpn, cgna_type="3BPN")
        self.assertMultiLineEqual(self.expected_pdb_3bpn_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3bpn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_molecule.to_itp(actual_molecule.name))
    def test_generate_nucleic_acid_from_base_list(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_molecule = nacidgen.generate_nucleic_acid_from_base_list("polyA10", self.base_list, self.potentials_3spn, generate_nucleic_acid_bead_chain, cg_type="3SPN")
        self.assertMultiLineEqual(self.expected_pdb_3spn_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3spn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_molecule.to_itp(actual_molecule.name))
        actual_molecule = nacidgen.generate_nucleic_acid_from_base_list("polyA10", self.base_list, self.potentials_3bpn, generate_nucleic_acid_bead_chain, cg_type="3BPN")
        self.assertMultiLineEqual(self.expected_pdb_3bpn_contents, actual_molecule.to_pdb())
        with open(self.expected_itp_3bpn, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_molecule.to_itp(actual_molecule.name))
    def test_create_monomers(self):
        """Test expected information is produced.

        Returns
        -------
        None.

        """
        actual_monomers = nacidgen.create_monomers(["A", "A","A"], self.coord_arrays, "3SPN")
        self.assertEqual(self.monomers, actual_monomers)
