# -*- coding: utf-8 -*-
"""
Script containing Nonbonded1BPA3BPNPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import numpy as np
import simtk.openmm as mm
from bpmsimulator.classes.potential.nonbonded_1bpa_3bpn_potential import Nonbonded1BPA3BPNPotential
import bpmsimulator.information.threebpndata as threebpndata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class ThreebpnNonbondedPotentialTestCase(unittest.TestCase):
    """"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[2]
        self.example_file = (parent_directory / "resources/multimolecule/forcefield1bpa3bpnmergedelectrostatic.itp").absolute().as_posix()
        self.expected_file = (parent_directory / "resources/onebpa/onebpanonbonded.xvg").absolute().as_posix()
        self.expected_catpi_file = (parent_directory / "resources/onebpa/onebpacatpinonbonded.xvg").absolute().as_posix()
        self.cat_pi_filename = "nonbondedtable_RK_FYW.xvg"
        self.actual_filename = "nonbondedtable.xvg"
        self.potential = Nonbonded1BPA3BPNPotential(ion_concentration=150.0, temperature=300,electrostatic_pairs=True,nucleotide_catpi=True)
        self.particle_positions = np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]])
        self.phosphate_particle = Particle("NP", bead_id=0, position=self.particle_positions[0],
                                  mass=threebpndata.BEAD_MASSES["NP"],
                                  charge=threebpndata.BEAD_CHARGES["NP"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NP"],
                                  element="PN1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
        self.sugar_particle = Particle("NR", 1,  position=self.particle_positions[1],
                                  mass=threebpndata.BEAD_MASSES["NR"],
                                  charge=threebpndata.BEAD_CHARGES["NR"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NR"],
                                  element="SD1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
        self.base_particle = Particle("NA", 2, position=self.particle_positions[2],
                                  mass=threebpndata.BEAD_MASSES["NA"],
                                  charge=threebpndata.BEAD_CHARGES["NA"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NA"],
                                  element="AN1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)
        if os.path.isfile(self.cat_pi_filename):
            os.remove(self.cat_pi_filename)
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ('NONBONDED', 'Nonbonded1BPA3BPNPotential')
        self.assertEqual(expected_value, self.potential.potential_type)
    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = """potential.Nonbonded1BPA3BPNPotential(150.0, 300, cation_pi=True,
    hydrophobicities={'A': 0.7, 'R': 0.005, 'N': 0.33, 'D': 0.005, 'C': 0.68, 'Q': 0.64, 'E': 0.005, 'G': 0.41, 'H': 0.53, 'I': 0.98, 'L': 1.0, 'K': 0.005, 'M': 0.78, 'F': 1.0, 'P': 0.65, 'S': 0.45, 'T': 0.51, 'W': 0.96, 'Y': 0.82, 'V': 0.94, 'NP': 0.07173, 'NR': 0.75472, 'NA': 0.28905, 'NC': 0.32009, 'NG': 0.04069, 'NU': 0.38218, 'NT': 0.38218},
    charges={'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'Q': 0, 'E': -1, 'G': 0, 'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0, 'NP': -1.0, 'NR': 0.0, 'NA': 0.0, 'NT': 0.0, 'NG': 0.0, 'NC': 0.0, 'NU': 0.0},
    repulsions={'C': 10, 'D': 10, 'S': 10, 'Q': 10, 'K': 10, 'I': 10, 'P': 10, 'T': 10, 'F': 10, 'N': 10, 'G': 10, 'H': 10, 'L': 10, 'R': 10, 'W': 10, 'A': 10, 'V': 10, 'E': 10, 'Y': 10, 'M': 10, 'NP': 10, 'NR': 10, 'NA': 10, 'NC': 10, 'NG': 10, 'NU': 10, 'NT': 10},
    alpha=0.27,
    hydrophobic_strength=13,
    electrostatic_pairs=True,
    electrostatic_interactions={'RR': {'C6': 10, 'C12': 10}, 'RK': {'C6': 10, 'C12': 10}, 'RD': {'C6': 10, 'C12': 10}, 'RE': {'C6': 10, 'C12': 10}, 'RNP': {'C6': 10, 'C12': 10}, 'KK': {'C6': 10, 'C12': 10}, 'KD': {'C6': 10, 'C12': 10}, 'KE': {'C6': 10, 'C12': 10}, 'KNP': {'C6': 10, 'C12': 10}, 'DD': {'C6': 10, 'C12': 10}, 'DE': {'C6': 10, 'C12': 10}, 'DNP': {'C6': 10, 'C12': 10}, 'EE': {'C6': 10, 'C12': 10}, 'ENP': {'C6': 10, 'C12': 10}, 'NPNP': {'C6': 10, 'C12': 10}},
    nonbonded_pairs=False,
    nonbonded_interactions=None,
    catpi={'RF': 4.3, 'RY': 5.0, 'RW': 6.7, 'KF': 1.79, 'KY': 3.13, 'KW': 4.26, 'RNA': 2.5, 'RNG': 2.5, 'RNC': 2.5, 'RNU': 2.5, 'KNA': 2.5, 'KNG': 2.5, 'KNC': 2.5, 'KNU': 2.5},
    nucleotide_catpi=True,
    r_catpi=0.45)"""
        actual_value = repr(self.potential)
        self.assertMultiLineEqual(expected_value, actual_value)
    def test_constants(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_constants = {}
        self.assertDictEqual(expected_constants, self.potential.constants)
    def test_functional_form(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_form = """"""
        self.assertMultiLineEqual(expected_form, self.potential.functional_form)
    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["r"], self.potential.parameters)
    @unittest.skip("Not implemented openmm interface")
    def test_openmm_potential(self):
        """Test expected potential is set.

        Returns
        -------
        None.

        """
        self.assertTrue(self.potential.openmm_potential is not None)
    @unittest.skip("Not implemented openmm interface")
    def test_add_force(self):
        """Test expected force is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.phosphate_particle)
        self.potential.add_force(self.sugar_particle)
        self.potential.add_force(self.base_particle)
        self.assertListEqual([-1.0,], list(self.potential.openmm_potential.getParticleParameters(0)))
        self.assertListEqual([0.0,], list(self.potential.openmm_potential.getParticleParameters(2)))
    @unittest.skip("Not implemented openmm interface")
    def test_add_exclusion(self):
        """Test expected exclusion is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.phosphate_particle)
        self.potential.add_force(self.sugar_particle)
        self.potential.add_force(self.base_particle)
        self.potential.add_exclusion(self.phosphate_particle, self.sugar_particle)
        self.potential.add_exclusion(self.sugar_particle, self.base_particle)
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="2.5" energy="step(r - 0.3) *potential;&#x0A;    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss" forceGroup="4" method="2" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="charge"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="1.2732761593863513" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169685e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1="-1"/>
		<Particle param1="0"/>
		<Particle param1="0"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="0" p2="1"/>
		<Exclusion p1="1" p2="2"/>
	</Exclusions>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        self.assertMultiLineEqual(expected_xml, mm.XmlSerializer.serialize(self.potential.openmm_potential))
    def test_initialise_globalparameters(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        self.assertEqual(None, self.potential.initalise_globalparameters())
    def test_create_bead_itp_contents(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        actual_contents =self.potential.create_bead_itp_contents()
        with open(self.example_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_tabulated_nonbonded_potentials(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        actual_filename = self.potential.create_tabulated_nonbonded_potentials(self.actual_filename,
                                                                               sigma=0.6)
        self.assertEqual(actual_filename, self.actual_filename)
        self.assertTrue(pathlib.Path(self.cat_pi_filename).is_file())
        with open(self.actual_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        with open(self.cat_pi_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_catpi_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """"""
        expected_dict ={'constants': {},
                        'functional_form': func_form, 
                        'parameters': ['r'],
                        'potential_type': ('NONBONDED', 'Nonbonded1BPA3BPNPotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
