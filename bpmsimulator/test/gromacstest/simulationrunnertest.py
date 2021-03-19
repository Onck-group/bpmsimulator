# -*- coding: utf-8 -*-
"""
Script containing simulationrunner test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import copy
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaassembler
import bpmsimulator.multimolecule.llpssystemassembler as llpsassember
import bpmsimulator.gromacs.dropletrunner as dropletrunner
import bpmsimulator.gromacs.simulationrunner as simulationrunner
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class SingleMolRunnerTestCase(unittest.TestCase):
    """Test case for single mol runner"""
    def setUp(self):
        """Set up for tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (parent_directory / "resources/Nup49_lowcharge.txt").absolute().as_posix()
        self.expected_pdb = (parent_directory / "resources/Nup49_lowcharge.pdb").absolute().as_posix()
        self.expected_itp = (parent_directory / "resources/Nup49_lowcharge.itp").absolute().as_posix()
        self.expected_ndx = (parent_directory / "resources/Nup49_lowcharge.ndx").absolute().as_posix()
        self.expected_forcefield_itp = (parent_directory / "resources/1bpaforcefield.itp").absolute().as_posix()
        self.expected_top = (parent_directory / "resources/Nup49_lowcharge.top").absolute().as_posix()
        self.actual_forcefield_itp = "forcefield.itp"
        self.expected_protein_files = {'itp': self.expected_itp,
                                       'ndx': self.expected_ndx,
                                       'pdb': self.expected_pdb}
        self.actual_pdb = "Nup49_lowcharge.pdb"
        self.actual_itp = "Nup49_lowcharge.itp"
        self.actual_ndx = "Nup49_lowcharge.ndx"
        self.actual_top_file = "nup49chain.top"
        self.actual_nonbonded = "nonbondedtable.xvg"
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB": OnebpaCoulombPotential(150.0, 300),
                             "DISPERSION":OnebpaDispersionPotential()}
        self.protein_dict = onebpaassembler.assemble_gromacs_onebpa_protein(self.example_file,
                                                                            self.potentials,
                                                                            top_filename=self.actual_top_file)
        self.produced_files = [self.actual_pdb, self.actual_itp, self.actual_ndx,
                               self.actual_top_file, self.actual_forcefield_itp,
                               self.actual_nonbonded]
        self.expected_mdp_files = {"EM": (parent_directory / "resources/expected_em.mdp").absolute().as_posix(), 
                                   "EQ": (parent_directory / "resources/expected_eq.mdp").absolute().as_posix(), 
                                   "MD": (parent_directory / "resources/expected_md.mdp").absolute().as_posix()
                }
        self.actual_mdp_files = {"EM":"EM_chain.mdp", 
                                 "EQ":"EQ_chain.mdp", 
                                 "MD":"MD_chain.mdp"
                                 }
        self.expected_command_dict = {
            "editconf": ['gmx', 'editconf', '-f', 'Nup49_lowcharge.pdb',
                             '-o', 'Nup49_lowchargebox.pdb', 
                             "-c", "-pbc","-bt", "cubic", '-box', "33",
                             "33", "33", '-center', "16.5", "16.5", "16.5",],
            "em_grompp": ['gmx', 'grompp', '-f', self.protein_dict["mdp_files"]["EM"],
                             '-c', 'Nup49_lowchargebox.pdb', '-p', 'nup49chain.top',
                             '-n', 'Nup49_lowcharge.ndx', '-o', 'Nup49_lowcharge_EM.tpr',
                             '-maxwarn', "4"],
            "em_mdrun": ['gmx', 'mdrun', '-s', 'Nup49_lowcharge_EM.tpr', '-o',
                         'Nup49_lowcharge_EM.trr', '-c', 'Nup49_lowcharge_EM.pdb',
                         '-g', 'Nup49_lowcharge_EM.log', '-e', 'Nup49_lowcharge_EM.edr',
                         '-v','-table', self.protein_dict["nonbonded_potential_file"],
                         "-tableb", *self.protein_dict["bonded_potential_files"],
                         '-maxh', "0.5"],
            "eq_grompp": ['gmx', 'grompp', '-f', self.protein_dict["mdp_files"]["EQ"],
                             '-c', 'Nup49_lowcharge_EM.pdb', '-p', 'nup49chain.top',
                             '-n', 'Nup49_lowcharge.ndx', '-o', 'Nup49_lowcharge_EQ.tpr',
                             '-maxwarn', "4"],
            "eq_mdrun": ['gmx', 'mdrun', '-s', 'Nup49_lowcharge_EQ.tpr', '-o',
                         'Nup49_lowcharge_EQ.trr', '-c', 'Nup49_lowcharge_EQ.pdb',
                         '-g', 'Nup49_lowcharge_EQ.log', '-e', 'Nup49_lowcharge_EQ.edr',
                         '-v','-table', self.protein_dict["nonbonded_potential_file"],
                         "-tableb", *self.protein_dict["bonded_potential_files"],
                         '-maxh', "0.5"],
            "md_grompp": ['gmx', 'grompp', '-f', self.protein_dict["mdp_files"]["MD"],
                             '-c', 'Nup49_lowcharge_EQ.pdb', '-p', 'nup49chain.top',
                             '-n', 'Nup49_lowcharge.ndx', '-o', 'Nup49_lowcharge_MD.tpr',
                             '-maxwarn', "4"],
            "md_mdrun": ['gmx', 'mdrun', '-s', 'Nup49_lowcharge_MD.tpr', '-o',
                         'Nup49_lowcharge_MD.trr', '-c', 'Nup49_lowcharge_MD.pdb',
                         '-g', 'Nup49_lowcharge_MD.log', '-e', 'Nup49_lowcharge_MD.edr',
                         '-v','-table', self.protein_dict["nonbonded_potential_file"],
                         "-tableb", *self.protein_dict["bonded_potential_files"]],
            }
        
        self.example_small_file = (parent_directory / "resources/Nup49start.txt").absolute().as_posix()
        self.expected_multi_pdb = (parent_directory / "resources/Nup49shortmulti3.pdb").absolute().as_posix()
        self.expected_multi_itp = (parent_directory / "resources/Nup49start.itp").absolute().as_posix()
        self.expected_multi_ndx = (parent_directory / "resources/Nup49shortmulti3.ndx").absolute().as_posix()
        self.expected_forcefield_itp = (parent_directory / "resources/onebpaforcefield.itp").absolute().as_posix()
        self.expected_multi_top = (parent_directory / "resources/Nup49shortmulti3.top").absolute().as_posix()
        self.expected_nonbonded = (parent_directory / "resources/onbpanonbonded.xvg").absolute().as_posix()
        self.actual_multi_forcefield_itp = "forcefield.itp"
        self.actual_multi_nonbonded = "nonbondedtable.xvg"
        self.expected_protein_files = {'itpfiles': [self.expected_forcefield_itp, self.expected_multi_itp],
                                       'ndx': self.expected_multi_ndx,
                                       'pdb': self.expected_multi_pdb,
                                       'top':self.expected_multi_top}
        self.actual_multi_pdb = "multimolsystem.pdb"
        self.actual_multi_itp = "Nup49start.itp"
        self.actual_multi_ndx = "system.ndx"
        self.actual_multi_top_file = "multimolsystem.top"
        
        self.produced_multi_files = [self.actual_multi_pdb, self.actual_multi_itp, self.actual_multi_ndx,
                               self.actual_multi_top_file, self.actual_forcefield_itp,
                               self.actual_multi_nonbonded, "traj.dcd"]
        self.mol_composition_information = {"proteins":[{"filename":self.example_small_file,
                                                         "frequency":3,
                                                         }],}
        self.multi_mdp_files = {"small_EQ":"small_EQ.mdp",
                          "large_EM": 'large_EM.mdp',
                          "large_EQ": 'large_EQ.mdp'}
        self.system_data = llpsassember.create_multimolecule_gromacs_data(self.mol_composition_information,
                                                                    copy.deepcopy(self.potentials),
                                                                    mdp_files=self.multi_mdp_files)
        
        self.droplet_command_dict = {
            "small_editconf": ['gmx', 'editconf', '-f', 'multimolsystem.pdb',
                               '-o', 'multimolsystemsmallbox.pdb', '-c',
                                '-pbc', '-bt', 'cubic', '-box', '5.37453792062852',
                                '5.37453792062852', '5.37453792062852', '-center',
                                '2.68726896031426', '2.68726896031426', '2.68726896031426'],
            "small_EQ_grompp": ['gmx', 'grompp', '-f', 'small_EQ.mdp', '-c',
                                'multimolsystemsmallbox.pdb', '-p', 'multimolsystem.top',
                                '-n', 'system.ndx', '-o', 'multimolsystem_smallEQ.tpr',
                                '-maxwarn', '4'],
            "small_EQ_mdrun": ['gmx', 'mdrun', '-s', 'multimolsystem_smallEQ.tpr',
                               '-o', 'multimolsystem_smallEQ.trr', '-c',
                               'multimolsystem_smallEQ.pdb', '-g',
                               'multimolsystem_smallEQ.log', '-e', 'multimolsystem_smallEQ.edr',
                               '-v', '-table', 'nonbondedtable.xvg', '-tableb',
                               *self.system_data["bonded_potential_files"]],
            "trjconv": ['gmx', 'trjconv', '-f', 'multimolsystem_smallEQ.pdb',
                        '-s', 'multimolsystem_smallEQ.tpr', '-o',
                        'multimolsystem_smallWhole.pdb', '-pbc',  'whole'],
            "large_editconf": ['gmx', 'editconf', '-f', 'multimolsystem_smallWhole.pdb',
                               '-o', 'multimolsystem_large.pdb', '-c',
                               '-pbc', '-bt', 'cubic', '-box',
                               '16.12361376188556', '16.12361376188556',
                               '16.12361376188556', '-center', '8.06180688094278',
                               '8.06180688094278', '8.06180688094278'],
            "large_EM_grompp": ['gmx', 'grompp', '-f', 'large_EM.mdp', '-c',
                                'multimolsystem_large.pdb', '-p', 'multimolsystem.top',
                                '-n', 'system.ndx', '-o', 'multimolsystem_largeEM.tpr',
                                '-maxwarn', '4'],
            "large_EM_mdrun": ['gmx', 'mdrun', '-s', 'multimolsystem_largeEM.tpr',
                               '-o', 'multimolsystem_largeEM.trr', '-c',
                               'multimolsystem_largeEM.pdb', '-g',
                               'multimolsystem_largeEM.log', '-e', 'multimolsystem_largeEM.edr',
                               '-v', '-table', 'nonbondedtable.xvg', '-tableb',
                               *self.system_data["bonded_potential_files"]],
            "large_EQ_grompp": ['gmx', 'grompp', '-f', 'large_EQ.mdp', '-c',
                                'multimolsystem_largeEM.pdb', '-p', 'multimolsystem.top',
                                '-n', 'system.ndx', '-o', 'multimolsystem_largeEQ.tpr',
                                '-maxwarn', '4'],
            "large_EQ_mdrun": ['gmx', 'mdrun', '-s', 'multimolsystem_largeEQ.tpr',
                               '-o', 'multimolsystem_largeEQ.trr', '-c',
                               'multimolsystem_largeEQ.pdb', '-g',
                               'multimolsystem_largeEQ.log', '-e', 'multimolsystem_largeEQ.edr',
                               '-v', '-table', 'nonbondedtable.xvg', '-tableb',
                               *self.system_data["bonded_potential_files"]]}
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        for filename in self.produced_files:
            if os.path.isfile(filename):
                os.remove(filename)
        for filename in self.produced_multi_files:
            if os.path.isfile(filename):
                os.remove(filename)
        for filename in self.actual_mdp_files.values():
            if os.path.isfile(filename):
                os.remove(filename)
    def test_process_mdp_data(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """
        self.assertIsNone(simulationrunner.process_mdp_data("singlemol", "AAstring"))
        self.assertDictEqual({}, simulationrunner.process_mdp_data("singlemol", "AAstring",
                                                                   mdpfiles={}))
        actual_mdp_files = simulationrunner.process_mdp_data("singlemol", "AAstring", 
                                                             mdpsettings={})
        self.assertDictEqual(self.actual_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(self.expected_mdp_files[mdp_type], "r") as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_mdp_files(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """
        
        actual_mdp_files = simulationrunner.create_mdp_files("singlemol", {})
        self.assertDictEqual(self.actual_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(self.expected_mdp_files[mdp_type], "r") as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_single_mol_mdp_files(self):
        """Test expected files are produced.

        Returns
        -------
        None.

        """
        actual_mdp_files = simulationrunner.create_single_mol_mdp_files({})
        self.assertDictEqual(self.actual_mdp_files, actual_mdp_files)
        for mdp_type, mdp_filename in actual_mdp_files.items():
            with open(mdp_filename, "r") as act_file:
                actual_contents = act_file.read()
                with open(self.expected_mdp_files[mdp_type], "r") as expfile:
                    expected_contents = expfile.read()
                    self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_full_commands_from_input_structure(self):
        """Test expected arg call lists are generated.

        Returns
        -------
        None.

        """
        actual_dict = simulationrunner.create_gromacs_calls("singlemol", self.example_file,
                                                            "AAstring",
                                                            top_filename=self.actual_top_file,
                                                            gmx_call= "gmx",ion_conc=150,
                                                            temperature=300)
        self.assertDictEqual(self.expected_command_dict, actual_dict)
        actual_droplet_dict = simulationrunner.create_gromacs_calls("droplet", self.mol_composition_information,
                                                            "AAstring",
                                                            top_filename=self.actual_multi_top_file,
                                                            gmx_call= "gmx",ion_conc=150,
                                                            temperature=300,
                                                            mdp_files=self.multi_mdp_files)
        self.assertDictEqual(self.droplet_command_dict, actual_droplet_dict)