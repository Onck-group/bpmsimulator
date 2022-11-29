# -*- coding: utf-8 -*-
"""
Script containing OnebpaNonbondedPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import simtk.openmm as mm
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import (
    OnebpaNonbondedPotential,
)
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpanonbondedPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[3]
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
        self.potential = OnebpaNonbondedPotential(150, 300)
        self.particle1 = Particle(
            "LYS",
            1,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle2 = Particle(
            "LYS",
            2,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle3 = Particle(
            "LYS",
            3,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle4 = Particle(
            "PRO",
            4,
            charge=onebpadata.DEFAULT_CHARGE["P"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["P"],
        )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("NONBONDED", "OnebpaNonbondedPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = """potential.onebpa.OnebpaNonbondedPotential(150, 300,
    hydrophobicities={'A': 0.7, 'R': 0.01, 'N': 0.28, 'D': 0.005, 'C': 0.68, 'Q': 0.55, 'E': 0.005, 'G': 0.45, 'H': 0.56, 'I': 0.98, 'L': 1.0, 'K': 0.01, 'M': 0.78, 'F': 1.0, 'P': 0.67, 'S': 0.44, 'T': 0.43, 'W': 0.95, 'Y': 0.95, 'V': 0.94, 'FA': 0.00022868608421681196, 'FR': 3.2669440602401713e-06, 'FN': 9.147443368672481e-05, 'FD': 1.6334720301200856e-06, 'FC': 0.00022215219609633167, 'FQ': 0.00017968192331320945, 'FE': 1.6334720301200856e-06, 'FG': 0.0001470124827108077, 'FH': 0.00018294886737344962, 'FI': 0.0003201605179035368, 'FL': 0.00032669440602401713, 'FK': 3.2669440602401713e-06, 'FM': 0.00025482163669873336, 'FF': 0.00032669440602401713, 'FP': 0.00021888525203609148, 'FS': 0.00014374553865056754, 'FT': 0.00014047859459032737, 'FW': 0.00031035968572281627, 'FY': 0.00031035968572281627, 'FV': 0.0003070927416625761},
    charges={'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'Q': 0, 'E': -1, 'G': 0, 'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0, 'FA': 0, 'FR': 1, 'FN': 0, 'FD': -1, 'FC': 0, 'FQ': 0, 'FE': -1, 'FG': 0, 'FH': 0, 'FI': 0, 'FL': 0, 'FK': 1, 'FM': 0, 'FF': 0, 'FP': 0, 'FS': 0, 'FT': 0, 'FW': 0, 'FY': 0, 'FV': 0},
    repulsions={'C': 5.0, 'D': 5.0, 'S': 5.0, 'Q': 5.0, 'K': 5.0, 'I': 5.0, 'P': 5.0, 'T': 5.0, 'F': 5.0, 'N': 5.0, 'G': 5.0, 'H': 5.0, 'L': 5.0, 'R': 5.0, 'W': 5.0, 'A': 5.0, 'V': 5.0, 'E': 5.0, 'Y': 5.0, 'M': 5.0, 'FC': 1.5, 'FD': 1.5, 'FS': 1.5, 'FQ': 1.5, 'FK': 1.5, 'FI': 1.5, 'FP': 1.5, 'FT': 1.5, 'FF': 1.5, 'FN': 1.5, 'FG': 1.5, 'FH': 1.5, 'FL': 1.5, 'FR': 1.5, 'FW': 1.5, 'FA': 1.5, 'FV': 1.5, 'FE': 1.5, 'FY': 1.5, 'FM': 1.5},
    alpha=0.15,
    hydrophobic_strength=6.5,
    electrostatic_pairs=False,
    electrostatic_interactions={'RR': {'C6': 5, 'C12': 5}, 'RK': {'C6': 5, 'C12': 5}, 'RD': {'C6': 5, 'C12': 5}, 'RE': {'C6': 5, 'C12': 5}, 'RFR': {'C6': 5, 'C12': 5}, 'RFK': {'C6': 5, 'C12': 5}, 'RFD': {'C6': 5, 'C12': 5}, 'RFE': {'C6': 5, 'C12': 5}, 'KK': {'C6': 5, 'C12': 5}, 'KD': {'C6': 5, 'C12': 5}, 'KE': {'C6': 5, 'C12': 5}, 'KFR': {'C6': 5, 'C12': 5}, 'KFK': {'C6': 5, 'C12': 5}, 'KFD': {'C6': 5, 'C12': 5}, 'KFE': {'C6': 5, 'C12': 5}, 'DD': {'C6': 5, 'C12': 5}, 'DE': {'C6': 5, 'C12': 5}, 'DFR': {'C6': 5, 'C12': 5}, 'DFK': {'C6': 5, 'C12': 5}, 'DFD': {'C6': 5, 'C12': 5}, 'DFE': {'C6': 5, 'C12': 5}, 'EE': {'C6': 5, 'C12': 5}, 'EFR': {'C6': 5, 'C12': 5}, 'EFK': {'C6': 5, 'C12': 5}, 'EFD': {'C6': 5, 'C12': 5}, 'EFE': {'C6': 5, 'C12': 5}, 'FRFR': {'C6': 5, 'C12': 5}, 'FRFK': {'C6': 5, 'C12': 5}, 'FRFD': {'C6': 5, 'C12': 5}, 'FRFE': {'C6': 5, 'C12': 5}, 'FKFK': {'C6': 5, 'C12': 5}, 'FKFD': {'C6': 5, 'C12': 5}, 'FKFE': {'C6': 5, 'C12': 5}, 'FDFD': {'C6': 5, 'C12': 5}, 'FDFE': {'C6': 5, 'C12': 5}, 'FEFE': {'C6': 5, 'C12': 5}},
    nonbonded_pairs=False,
    nonbonded_interactions=None)"""
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)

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
        expected_form = """step(2.5-r)* dispersion + coulombic;
dispersion = linpot + innerpot + outpot;
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );
linepsrep = epsrep *(hterm + (0.3-r)* dhterm);
innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);
innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
innerepsrep = epsrep *(sigma / r)^8;
outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; 
epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;
coulombic = step(r - 0.3) *cpotential;
cpotential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z)
"""
        self.assertMultiLineEqual(expected_form, self.potential.functional_form)

    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["r"], self.potential.parameters)

    def test_openmm_potential(self):
        """Test expected potential is set.

        Returns
        -------
        None.

        """
        self.assertTrue(self.potential.openmm_potential is not None)

    def test_add_force(self):
        """Test expected force is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.particle1)
        self.potential.add_force(self.particle4)
        self.assertListEqual(
            [0.005, 1.0], list(self.potential.openmm_potential.getParticleParameters(0))
        )
        self.assertListEqual(
            [0.65, 0.0], list(self.potential.openmm_potential.getParticleParameters(1))
        )

    def test_add_exclusion(self):
        """Test expected exclusion is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.particle1)
        self.potential.add_force(self.particle2)
        self.potential.add_force(self.particle3)
        self.potential.add_force(self.particle4)
        self.potential.add_exclusion(self.particle1, self.particle2)
        self.potential.add_exclusion(self.particle2, self.particle3)
        self.potential.add_exclusion(self.particle3, self.particle4)
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="5" energy="step(2.5-r)* dispersion + coulombic;&#x0A;dispersion = linpot + innerpot + outpot;&#x0A;linpot = step(0.3-r)*(linepsdep + linepsrep);&#x0A;linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );&#x0A;linepsrep = epsrep *(hterm + (0.3-r)* dhterm);&#x0A;innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);&#x0A;innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);&#x0A;innerepsrep = epsrep *(sigma / r)^8;&#x0A;outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; &#x0A;epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;&#x0A;coulombic = step(r - 0.3) *cpotential;&#x0A;cpotential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;&#x0A;exponential = exp(r/z)&#x0A;" forceGroup="4" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="epsi"/>
		<Parameter name="charge"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="10" name="epsrep"/>
		<Parameter default=".6" name="sigma"/>
		<Parameter default=".27" name="alpha"/>
		<Parameter default="13" name="epsHP"/>
		<Parameter default="-85" name="gterm"/>
		<Parameter default="-1706.6666666666667" name="dgterm"/>
		<Parameter default="256" name="hterm"/>
		<Parameter default="6826.666666666666" name="dhterm"/>
		<Parameter default="1.2732761593863513" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169688e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
		<Parameter default=".25" name="z"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".65" param2="0"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="1" p2="2"/>
		<Exclusion p1="2" p2="3"/>
		<Exclusion p1="3" p2="4"/>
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
            self.actual_filename, ion_conc=150, temperature=300, sigma=0.6
        )
        self.assertEqual(actual_filename, self.actual_filename)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """step(2.5-r)* dispersion + coulombic;
dispersion = linpot + innerpot + outpot;
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );
linepsrep = epsrep *(hterm + (0.3-r)* dhterm);
innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);
innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
innerepsrep = epsrep *(sigma / r)^8;
outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; 
epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;
coulombic = step(r - 0.3) *cpotential;
cpotential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z)
"""
        expected_dict = {
            "constants": {},
            "functional_form": func_form,
            "parameters": ["r"],
            "potential_type": ("NONBONDED", "OnebpaNonbondedPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
