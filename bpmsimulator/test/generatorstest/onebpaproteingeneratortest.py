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
from bpmsimulator.classes.molecule.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.molecule.onebpacationpiprotein import OneBPACationPiProtein
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential
from bpmsimulator.classes.potential.onebpa.onebpacationpitpotential import OnebpaCationPiPotential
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
        self.example_file = (parent_directory / "resources/Nup49_lowcharge.txt").absolute().as_posix()
        self.expected_pdb = (parent_directory / "resources/Nup49_lowcharge.pdb").absolute().as_posix()
        self.expected_itp = (parent_directory / "resources/Nup49_lowcharge.itp").absolute().as_posix()
        self.expected_ndx = (parent_directory / "resources/Nup49_catpi.ndx").absolute().as_posix()
        self.name, self.residue_list = onebpagen.proteinreader.read_residue_list_file(self.example_file)
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB": OnebpaCoulombPotential(150.0, 300),
                             "DISPERSION":OnebpaDispersionPotential()}
        self.catpipotentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                                "ANGULAR":OnebpaAnglePotential(),
                                "DIHEDRAL":OnebpaDihedralPotential(),
                                "COULOMB": OnebpaCoulombPotential(150.0, 300),
                                "DISPERSION":OnebpaDispersionPotential(),
                                "CATIONPI":OnebpaCationPiPotential()}
    def test_generate_protein_from_residue_list_file(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_residue_list_file(self.example_file, self.potentials)
        with open(self.expected_pdb, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.read()
            self.assertMultiLineEqual(expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_protein.to_itp(actual_protein.name))
    def test_generate_cationpi_protein_from_residue_list(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_cationpi_protein_from_residue_list(self.name,
                                                                      self.residue_list,
                                                                      self.potentials,
                                                                      position_generator=onebpagen.coordgen.generate_bead_coil)
        with open(self.expected_pdb, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.read()
            self.assertMultiLineEqual(expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_protein.to_itp(actual_protein.name))
        expected_ndx_contents = {'MOLECULE': ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27', '28', '29', '30', '31', '32', '33', '34', '35', '36', '37', '38', '39', '40', '41', '42', '43', '44', '45', '46', '47', '48', '49', '50', '51', '52', '53', '54', '55', '56', '57', '58', '59', '60', '61', '62', '63', '64', '65', '66', '67', '68', '69', '70', '71', '72', '73', '74', '75', '76', '77', '78', '79', '80', '81', '82', '83', '84', '85', '86', '87', '88', '89', '90', '91', '92', '93', '94', '95', '96', '97', '98', '99', '100', '101', '102', '103', '104', '105', '106', '107', '108', '109', '110', '111', '112', '113', '114', '115', '116', '117', '118', '119', '120', '121', '122', '123', '124', '125', '126', '127', '128', '129', '130', '131', '132', '133', '134', '135', '136', '137', '138', '139', '140', '141', '142', '143', '144', '145', '146', '147', '148', '149', '150', '151', '152', '153', '154', '155', '156', '157', '158', '159', '160', '161', '162', '163', '164', '165', '166', '167', '168', '169', '170', '171', '172', '173', '174', '175', '176', '177', '178', '179', '180', '181', '182', '183', '184', '185', '186', '187', '188', '189', '190', '191', '192', '193', '194', '195', '196', '197', '198', '199', '200', '201', '202', '203', '204', '205', '206', '207', '208', '209', '210', '211', '212', '213', '214', '215', '216', '217', '218', '219', '220', '221', '222', '223', '224', '225', '226', '227', '228', '229', '230', '231', '232', '233', '234', '235', '236', '237', '238', '239', '240', '241', '242', '243', '244', '245', '246', '247', '248', '249', '250', '251'], 'CHAIN': ['1', '3', '4', '5', '7', '8', '9', '10', '11', '12', '13', '14', '15', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27', '28', '29', '30', '32', '34', '35', '36', '37', '38', '39', '40', '41', '42', '43', '44', '45', '46', '47', '48', '49', '51', '52', '54', '55', '56', '57', '58', '59', '60', '61', '62', '63', '64', '66', '67', '68', '69', '70', '71', '72', '73', '74', '75', '76', '78', '79', '80', '81', '82', '83', '84', '85', '86', '87', '89', '90', '92', '93', '94', '95', '96', '97', '98', '99', '100', '101', '102', '104', '105', '106', '107', '108', '109', '110', '111', '112', '113', '114', '116', '117', '118', '119', '120', '121', '122', '123', '125', '126', '128', '129', '130', '131', '132', '133', '134', '135', '136', '137', '138', '139', '140', '141', '142', '143', '144', '145', '146', '147', '148', '149', '151', '152', '154', '155', '156', '157', '158', '159', '160', '162', '163', '164', '165', '166', '167', '168', '169', '170', '171', '172', '173', '174', '175', '176', '178', '179', '181', '182', '183', '184', '185', '186', '188', '189', '190', '191', '192', '193', '194', '195', '196', '197', '198', '199', '200', '202', '203', '205', '206', '207', '208', '209', '210', '211', '213', '214', '215', '216', '217', '218', '219', '220', '221', '222', '223', '224', '225', '226', '227', '228', '229', '230', '231', '232', '233', '234', '236', '237', '238', '239', '240', '241', '242', '243', '244', '245', '246', '247', '248', '249', '250', '251'], 'RK': ['6', '53', '91', '124', '153', '180', '204'], 'FYW': ['2', '16', '31', '33', '50', '65', '77', '88', '103', '115', '127', '150', '161', '177', '187', '201', '212', '235']}
        self.assertDictEqual(expected_ndx_contents, actual_protein.to_ndx())
    def test_generate_protein_from_residue_list(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_residue_list(self.name,
                                                                      self.residue_list,
                                                                      self.potentials,
                                                                      position_generator=onebpagen.coordgen.generate_bead_coil)
        with open(self.expected_pdb, "r") as exp_pdb:
            expected_pdb_contents = exp_pdb.read()
            self.assertMultiLineEqual(expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_protein.to_itp(actual_protein.name))
    def test_create_monomers(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_monomers = {
                         0:OnebpaMonomer("MET", [0.0,0.0,0.0], 0, 1),
                         1:OnebpaMonomer("PHE", [3.800,0.0,0.0], 1, 2),
                         2:OnebpaMonomer("GLY", [5.700, 3.291,0.0], 2, 3),
                         3:OnebpaMonomer("LEU", [3.800, 6.582,0.0], 3, 4),
                         4:OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 4, 5),
            }
        input_positions = onebpagen.coordgen.generate_bead_coil(5)
        input_residues = ["MET", "PHE", "GLY", "LEU", "ASN"]
        actual_monomers = onebpagen.create_monomers(input_residues, input_positions)
        self.assertDictEqual(expected_monomers, actual_monomers)
    
        
        