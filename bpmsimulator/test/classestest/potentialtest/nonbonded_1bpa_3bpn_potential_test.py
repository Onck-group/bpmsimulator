# -*- coding: utf-8 -*-
"""
Script containing Nonbonded1BPA3BPNPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import numpy as np
import simtk.openmm as mm
from bpmsimulator.classes.potential.nonbonded_1bpa_3bpn_potential import (
    Nonbonded1BPA3BPNPotential,
)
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
        self.example_file = (
            (
                parent_directory
                / "resources/multimolecule/forcefield1bpa3bpnmergedelectrostatic.itp"
            )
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
        self.cat_pi_filename = "onebpacatpinonbonded.xvg"
        self.actual_filename = "onebpanonbonded.xvg"
        self.potential = Nonbonded1BPA3BPNPotential(
            ion_concentration=150.0,
            temperature=300,
            electrostatic_pairs=True,
            nucleotide_catpi=False,
            nonbonded_pairs=True,
        )
        self.particle_positions = np.array(
            [[0.0, 0.0, 0.0], [0.0, 0.0, 3.9], [4.5, 0.0, 0.0]]
        )
        self.phosphate_particle = Particle(
            "NP",
            bead_id=0,
            position=self.particle_positions[0],
            mass=threebpndata.BEAD_MASSES["NP"],
            charge=threebpndata.BEAD_CHARGES["NP"],
            diameter=threebpndata.BEAD_DIAMETERS["NP"],
            element="PN1",
            hydrophobicity=threebpndata.BEAD_EPSILON,
        )
        self.sugar_particle = Particle(
            "NR",
            1,
            position=self.particle_positions[1],
            mass=threebpndata.BEAD_MASSES["NR"],
            charge=threebpndata.BEAD_CHARGES["NR"],
            diameter=threebpndata.BEAD_DIAMETERS["NR"],
            element="SD1",
            hydrophobicity=threebpndata.BEAD_EPSILON,
        )
        self.base_particle = Particle(
            "NA",
            2,
            position=self.particle_positions[2],
            mass=threebpndata.BEAD_MASSES["NA"],
            charge=threebpndata.BEAD_CHARGES["NA"],
            diameter=threebpndata.BEAD_DIAMETERS["NA"],
            element="AN1",
            hydrophobicity=threebpndata.BEAD_EPSILON,
        )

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
        expected_value = ("NONBONDED", "Nonbonded1BPA3BPNPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = """potential.Nonbonded1BPA3BPNPotential(150.0, 300, cation_pi=True,
    hydrophobicities={'A': 0.7, 'R': 0.01, 'N': 0.28, 'D': 0.005, 'C': 0.68, 'Q': 0.4, 'E': 0.005, 'G': 0.45, 'H': 0.56, 'I': 0.98, 'L': 1.0, 'K': 0.01, 'M': 0.78, 'F': 0.8, 'P': 0.67, 'S': 0.42, 'T': 0.43, 'W': 0.8, 'Y': 0.55, 'V': 0.94, 'FA': 0.06492594907429178, 'FR': 0.0009275135582041683, 'FN': 0.025970379629716715, 'FD': 0.0004637567791020841, 'FC': 0.06307092195788344, 'FQ': 0.03710054232816673, 'FE': 0.0004637567791020841, 'FG': 0.04173811011918757, 'FH': 0.05194075925943343, 'FI': 0.09089632870400849, 'FL': 0.09275135582041683, 'FK': 0.0009275135582041683, 'FM': 0.07234605753992512, 'FF': 0.07420108465633346, 'FP': 0.06214340839967928, 'FS': 0.03895556944457507, 'FT': 0.039883083002779235, 'FW': 0.07420108465633346, 'FY': 0.05101324570122926, 'FV': 0.08718627447119182, 'NP': 0.07173, 'NR': 0.75472, 'NA': 0.28905, 'NC': 0.32009, 'NG': 0.04069, 'NU': 0.38218, 'NT': 0.38218, 'NN': 0.44427, 'PEG': 0.0},
    charges={'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'Q': 0, 'E': -1, 'G': 0, 'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0, 'FA': 0, 'FR': 1, 'FN': 0, 'FD': -1, 'FC': 0, 'FQ': 0, 'FE': -1, 'FG': 0, 'FH': 0, 'FI': 0, 'FL': 0, 'FK': 1, 'FM': 0, 'FF': 0, 'FP': 0, 'FS': 0, 'FT': 0, 'FW': 0, 'FY': 0, 'FV': 0, 'NP': -1.0, 'NR': 0.0, 'NA': 0.0, 'NT': 0.0, 'NG': 0.0, 'NC': 0.0, 'NU': 0.0, 'NN': 0.0, 'PEG': 0.0},
    repulsions={'C': 5.0, 'D': 5.0, 'S': 5.0, 'Q': 5.0, 'K': 5.0, 'I': 5.0, 'P': 5.0, 'T': 5.0, 'F': 5.0, 'N': 5.0, 'G': 5.0, 'H': 5.0, 'L': 5.0, 'R': 5.0, 'W': 5.0, 'A': 5.0, 'V': 5.0, 'E': 5.0, 'Y': 5.0, 'M': 5.0, 'FC': 3.5, 'FD': 3.5, 'FS': 3.5, 'FQ': 3.5, 'FK': 3.5, 'FI': 3.5, 'FP': 3.5, 'FT': 3.5, 'FF': 3.5, 'FN': 3.5, 'FG': 3.5, 'FH': 3.5, 'FL': 3.5, 'FR': 3.5, 'FW': 3.5, 'FA': 3.5, 'FV': 3.5, 'FE': 3.5, 'FY': 3.5, 'FM': 3.5, 'NP': 5, 'NR': 5, 'NA': 5, 'NC': 5, 'NG': 5, 'NU': 5, 'NT': 5, 'NN': 5, 'PEG': 1280},
    alpha=0.15,
    hydrophobic_strength=6.5,
    electrostatic_pairs=True,
    electrostatic_interactions={'RR': {'C6': 5, 'C12': 5}, 'RK': {'C6': 5, 'C12': 5}, 'RD': {'C6': 5, 'C12': 5}, 'RE': {'C6': 5, 'C12': 5}, 'RNP': {'C6': 5, 'C12': 5}, 'RFR': {'C6': 5, 'C12': 5}, 'RFK': {'C6': 5, 'C12': 5}, 'RFD': {'C6': 5, 'C12': 5}, 'RFE': {'C6': 5, 'C12': 5}, 'KK': {'C6': 5, 'C12': 5}, 'KD': {'C6': 5, 'C12': 5}, 'KE': {'C6': 5, 'C12': 5}, 'KNP': {'C6': 5, 'C12': 5}, 'KFR': {'C6': 5, 'C12': 5}, 'KFK': {'C6': 5, 'C12': 5}, 'KFD': {'C6': 5, 'C12': 5}, 'KFE': {'C6': 5, 'C12': 5}, 'DD': {'C6': 5, 'C12': 5}, 'DE': {'C6': 5, 'C12': 5}, 'DNP': {'C6': 5, 'C12': 5}, 'DFR': {'C6': 5, 'C12': 5}, 'DFK': {'C6': 5, 'C12': 5}, 'DFD': {'C6': 5, 'C12': 5}, 'DFE': {'C6': 5, 'C12': 5}, 'EE': {'C6': 5, 'C12': 5}, 'ENP': {'C6': 5, 'C12': 5}, 'EFR': {'C6': 5, 'C12': 5}, 'EFK': {'C6': 5, 'C12': 5}, 'EFD': {'C6': 5, 'C12': 5}, 'EFE': {'C6': 5, 'C12': 5}, 'NPNP': {'C6': 5, 'C12': 5}, 'NPFR': {'C6': 5, 'C12': 5}, 'NPFK': {'C6': 5, 'C12': 5}, 'NPFD': {'C6': 5, 'C12': 5}, 'NPFE': {'C6': 5, 'C12': 5}, 'FRFR': {'C6': 5, 'C12': 5}, 'FRFK': {'C6': 5, 'C12': 5}, 'FRFD': {'C6': 5, 'C12': 5}, 'FRFE': {'C6': 5, 'C12': 5}, 'FKFK': {'C6': 5, 'C12': 5}, 'FKFD': {'C6': 5, 'C12': 5}, 'FKFE': {'C6': 5, 'C12': 5}, 'FDFD': {'C6': 5, 'C12': 5}, 'FDFE': {'C6': 5, 'C12': 5}, 'FEFE': {'C6': 5, 'C12': 5}},
    nonbonded_pairs=True,
    nonbonded_interactions={'RG': {'C6': 5, 'C12': 5}, 'KG': {'C6': 5, 'C12': 5}, 'DG': {'C6': 5, 'C12': 5}, 'EG': {'C6': 5, 'C12': 5}, 'RS': {'C6': 5, 'C12': 5}, 'KS': {'C6': 5, 'C12': 5}, 'DS': {'C6': 5, 'C12': 5}, 'ES': {'C6': 5, 'C12': 5}, 'RQ': {'C6': 5, 'C12': 5}, 'KQ': {'C6': 5, 'C12': 5}, 'DQ': {'C6': 5, 'C12': 5}, 'EQ': {'C6': 5, 'C12': 5}, 'FF': {'C6': 7.5, 'C12': 5}, 'FY': {'C6': 7.745966692414834, 'C12': 5}, 'FW': {'C6': 7.984359711335656, 'C12': 5}, 'FH': {'C6': 6.98212002188447, 'C12': 5}, 'FFF': {'C6': 7.5, 'C12': 5}, 'FFY': {'C6': 7.745966692414834, 'C12': 5}, 'FFW': {'C6': 7.984359711335656, 'C12': 5}, 'FFH': {'C6': 6.98212002188447, 'C12': 5}, 'YY': {'C6': 8.0, 'C12': 5}, 'YW': {'C6': 8.246211251235321, 'C12': 5}, 'YH': {'C6': 7.211102550927978, 'C12': 5}, 'YFF': {'C6': 7.745966692414834, 'C12': 5}, 'YFY': {'C6': 8.0, 'C12': 5}, 'YFW': {'C6': 8.246211251235321, 'C12': 5}, 'YFH': {'C6': 7.211102550927978, 'C12': 5}, 'WW': {'C6': 8.5, 'C12': 5}, 'WH': {'C6': 7.433034373659253, 'C12': 5}, 'WFF': {'C6': 7.984359711335656, 'C12': 5}, 'WFY': {'C6': 8.246211251235321, 'C12': 5}, 'WFW': {'C6': 8.5, 'C12': 5}, 'WFH': {'C6': 7.433034373659253, 'C12': 5}, 'HH': {'C6': 6.5, 'C12': 5}, 'HFF': {'C6': 6.98212002188447, 'C12': 5}, 'HFY': {'C6': 7.211102550927978, 'C12': 5}, 'HFW': {'C6': 7.433034373659253, 'C12': 5}, 'HFH': {'C6': 6.5, 'C12': 5}, 'FFFF': {'C6': 7.5, 'C12': 5}, 'FFFY': {'C6': 7.745966692414834, 'C12': 5}, 'FFFW': {'C6': 7.984359711335656, 'C12': 5}, 'FFFH': {'C6': 6.98212002188447, 'C12': 5}, 'FYFY': {'C6': 8.0, 'C12': 5}, 'FYFW': {'C6': 8.246211251235321, 'C12': 5}, 'FYFH': {'C6': 7.211102550927978, 'C12': 5}, 'FWFW': {'C6': 8.5, 'C12': 5}, 'FWFH': {'C6': 7.433034373659253, 'C12': 5}, 'FHFH': {'C6': 6.5, 'C12': 5}},
    catpi={'RF': 6.3, 'RY': 7.0, 'RW': 8.7, 'KF': 3.79, 'KY': 5.13, 'KW': 6.26, 'FRF': 6.3, 'FRY': 7.0, 'FRW': 8.7, 'FKF': 3.79, 'FKY': 5.13, 'FKW': 6.26, 'RFF': 6.3, 'RFY': 7.0, 'RFW': 8.7, 'KFF': 3.79, 'KFY': 5.13, 'KFW': 6.26, 'FRFF': 6.3, 'FRFY': 7.0, 'FRFW': 8.7, 'FKFF': 3.79, 'FKFY': 5.13, 'FKFW': 6.26},
    nucleotide_catpi=False,
    r_catpi=0.6)"""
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
        self.assertListEqual(
            [
                -1.0,
            ],
            list(self.potential.openmm_potential.getParticleParameters(0)),
        )
        self.assertListEqual(
            [
                0.0,
            ],
            list(self.potential.openmm_potential.getParticleParameters(2)),
        )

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
        self.assertMultiLineEqual(
            expected_xml, mm.XmlSerializer.serialize(self.potential.openmm_potential)
        )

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
        actual_contents = self.potential.create_bead_itp_contents()
        with open(self.example_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_create_tabulated_nonbonded_potentials(self, openmock):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        actual_filename = self.potential.create_tabulated_nonbonded_potentials(
            self.actual_filename,
            sigma=0.6,
            catpifilename=self.cat_pi_filename,
        )
        self.assertEqual(actual_filename, self.actual_filename)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)
        with open(self.expected_catpi_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """"""
        expected_dict = {
            "constants": {},
            "functional_form": func_form,
            "parameters": ["r"],
            "potential_type": ("NONBONDED", "Nonbonded1BPA3BPNPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
