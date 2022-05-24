# -*- coding: utf-8 -*-
"""
Script containing test case for converting to JSON input files.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
import bpmsimulator.io.jsoninputreader as jsonreader
import bpmsimulator.io.jsoninputconverter as jsoninputconverter

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class JSONInputConverterTestCase(unittest.TestCase):
    """Test case for jsoninputreader module methods."""
    def setUp(self):
        """Set up before test.

        Returns
        -------
        None.

        """
        self.maxDiff =None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_protein_file = (parent_directory / "resources/onebpa/Nup49start.txt").absolute().as_posix()
        self.example_pdb_file = (parent_directory / "resources/exampleatomicrna.pdb").absolute().as_posix()
        self.example_singlemol_system_json_file = (parent_directory / "resources/jsonexamples/singlemoleculesystem.json").absolute().as_posix()
        self.example_protein_json = jsoninputconverter.create_molecule_from_fasta_sequence("Nup49start", "MFGLNKASST")
        
        self.molecule_data_list = [{"mol_name":"Nup49start",
                               "sequence":"MFGLNKASST", 
                               "frequency": 3}]
        self.example_multimol_json = jsoninputconverter.assemble_molecule_json(self.molecule_data_list)
        
        self.example_single_mol_json = {'cg_models': {'nucleic_acid': '3BPN', 'protein': '1BPA'},
                         
                         'ion_conc': 150.0,
                         'molecule': {'mol_name': 'Nup49start',
                                      'mol_type': 'protein',
                                      'sequence': ['MET',
                                                   'PHE',
                                                   'GLY',
                                                   'LEU',
                                                   'ASN',
                                                   'LYS',
                                                   'ALA',
                                                   'SER',
                                                   'SER',
                                                   'THR']},
                         'sim_type': 'singlemol',
                         'temperature': 300.0}
        self.example_multimol_system_json = {'cg_models': {'nucleic_acid': '3BPN', 'protein': '1BPA'},
                         'conc_type': 'molecule',
                         'ion_conc': 150.0,
                         'molecules': [{'frequency': 3,
                          'mol_name': 'Nup49start',
                          'mol_type': 'protein',
                          'sequence': ['MET',
                                       'PHE',
                                       'GLY',
                                       'LEU',
                                       'ASN',
                                       'LYS',
                                       'ALA',
                                       'SER',
                                       'SER',
                                       'THR']}],
                         'scale_factor': 10,
                         'sim_type': 'multimol',
                         'target_conc': 200.0,
                         'target_species': 'ALL_MOLECULES',
                         'temperature': 300.0}
        self.json_file = "system.json"
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if pathlib.Path(self.json_file).is_file():
            os.remove(self.json_file)
    def test_create_singlemol_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        jsoninputconverter.create_singlemol_json(self.json_file, "MFGLNKASST",
                                                 mol_name="Nup49start", protein_type="1BPA")
        self.assertDictEqual(self.example_single_mol_json, jsonreader.read_json_file(self.json_file))
        
        
    def test_create_multimolecule_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        jsoninputconverter.create_multimolecule_json(self.json_file, self.molecule_data_list, protein_type="1BPA")
        self.assertDictEqual(self.example_multimol_system_json, jsonreader.read_json_file(self.json_file))

    def test_write_system_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        jsoninputconverter.write_system_json(self.json_file, self.example_single_mol_json)
        self.assertDictEqual(self.example_single_mol_json, jsonreader.read_json_file(self.json_file))

    def test_create_system_information(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_dict = {'cg_models': {'nucleic_acid': '3BPN', 'protein': '1BPAcatpi'},
                         'ion_conc': 150.0,
                         'sim_type': 'singlemol',
                         'temperature': 300.0}
        actual_dict = jsoninputconverter.create_system_information()
        self.assertDictEqual(expected_dict, actual_dict)
    def test_assign_cg_models(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_cg_models =  {'nucleic_acid': '3BPN', 'protein': '1BPAcatpi'}
        actual_cg_models = jsoninputconverter.assign_cg_models()
        self.assertDictEqual(expected_cg_models, actual_cg_models)
    def test_create_singlemolecule_system_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_json = self.example_single_mol_json
        actual_json = jsoninputconverter.create_singlemolecule_system_json(self.example_protein_json,
                                                                           protein_type="1BPA")
        self.assertDictEqual(expected_json, actual_json)
    def test_create_multimolecule_system_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_json = self.example_multimol_system_json
        molecule_json = self.example_multimol_json
        actual_json = jsoninputconverter.create_multimolecule_system_json(molecule_json, protein_type="1BPA")
        self.assertDictEqual(expected_json, actual_json)
    def test_assemble_molecule_json(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_list = [{'frequency': 3,
                          'mol_name': 'Nup49start',
                          'mol_type': 'protein',
                          'sequence': ['MET',
                                       'PHE',
                                       'GLY',
                                       'LEU',
                                       'ASN',
                                       'LYS',
                                       'ALA',
                                       'SER',
                                       'SER',
                                       'THR']}]

        self.assertListEqual(expected_list, self.example_multimol_json)
    def test_create_molecule_from_pdb_file(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        actual_dict = jsoninputconverter.create_molecule_from_pdb_file("rnahairpin", self.example_pdb_file, mol_type="nucleic_acid")
        with open(self.example_pdb_file, "r") as pdbfile:
            pdb_contents = pdbfile.read()
            expected_dict = {
            "mol_name":"rnahairpin",
            "pdb_contents": pdb_contents,
            "pdb_type": "atomic",
            "mol_type": "nucleic_acid",
            }
        
            self.assertDictEqual(expected_dict, actual_dict)
    def test_create_molecule_from_fasta_sequence(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_dict = {'mol_name': 'Nup49start',
                         'mol_type': 'protein',
                         'sequence': ['MET',
                                      'PHE',
                                      'GLY',
                                      'LEU',
                                      'ASN',
                                      'LYS',
                                      'ALA',
                                      'SER',
                                      'SER',
                                      'THR']}
        actual_dict  = self.example_protein_json
        self.assertDictEqual(expected_dict, actual_dict)

    def test_read_molecule_textfile(self):
        """Test expected json is read in.

        Returns
        -------
        None.

        """
        expected_dict = {'mol_name': 'Nup49start',
                         'mol_type': 'protein',
                         'sequence': ['MET',
                                      'PHE',
                                      'GLY',
                                      'LEU',
                                      'ASN',
                                      'LYS',
                                      'ALA',
                                      'SER',
                                      'SER',
                                      'THR']}
        actual_dict  = jsoninputconverter.read_molecule_textfile(self.example_protein_file)
        self.assertDictEqual(expected_dict, actual_dict)
