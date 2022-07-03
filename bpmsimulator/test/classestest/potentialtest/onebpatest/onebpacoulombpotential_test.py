# -*- coding: utf-8 -*-
"""
Script containing OnebpaCoulombPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import simtk.openmm as mm
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import (
    OnebpaCoulombPotential,
)
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaCoulombPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.potential = OnebpaCoulombPotential(
            ion_concentration=150.0, temperature=300
        )
        self.particle1 = Particle(
            "LYS",
            0,
            charge=onebpadata.DEFAULT_charge["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle2 = Particle(
            "LYS",
            1,
            charge=onebpadata.DEFAULT_charge["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle3 = Particle(
            "LYS",
            2,
            charge=onebpadata.DEFAULT_charge["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle4 = Particle(
            "PRO",
            3,
            charge=onebpadata.DEFAULT_charge["P"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["P"],
        )

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("COULOMBIC", "OnebpaCoulombPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.onebpa.OnebpaCoulombPotential(150.0, 300)"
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
        expected_form = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z) """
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
        self.potential.add_force(self.particle2)
        self.potential.add_force(self.particle3)
        self.potential.add_force(self.particle4)
        self.assertListEqual(
            [
                1.0,
            ],
            list(self.potential.openmm_potential.getParticleParameters(0)),
        )
        self.assertListEqual(
            [
                0.0,
            ],
            list(self.potential.openmm_potential.getParticleParameters(3)),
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
<Force cutoff="5" energy="step(r - 0.3) *potential;&#x0A;    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;&#x0A;exponential = exp(r/z) " forceGroup="4" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="charge"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="1.2732761593863513" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169688e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
		<Parameter default=".25" name="z"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1="1"/>
		<Particle param1="1"/>
		<Particle param1="1"/>
		<Particle param1="0"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="0" p2="1"/>
		<Exclusion p1="1" p2="2"/>
		<Exclusion p1="2" p2="3"/>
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

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z) """
        expected_dict = {
            "constants": {},
            "functional_form": func_form,
            "parameters": ["r"],
            "potential_type": ("COULOMBIC", "OnebpaCoulombPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
