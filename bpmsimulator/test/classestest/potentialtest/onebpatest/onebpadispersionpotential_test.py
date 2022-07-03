# -*- coding: utf-8 -*-
"""
Script containing OnebpaDispersionPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import simtk.openmm as mm
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import (
    OnebpaDispersionPotential,
)
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaInnerDispersionPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.potential = OnebpaDispersionPotential()
        self.particle1 = Particle(
            "LYS",
            1,
            charge=onebpadata.DEFAULT_charge["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle2 = Particle(
            "LYS",
            2,
            charge=onebpadata.DEFAULT_charge["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle3 = Particle(
            "LYS",
            3,
            charge=onebpadata.DEFAULT_charge["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle4 = Particle(
            "PRO",
            4,
            charge=onebpadata.DEFAULT_charge["P"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["P"],
        )

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("DISPERSION", "OnebpaDispersionPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.onebpa.OnebpaDispersionPotential()"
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
        expected_form = """linpot + innerpot + outpot;
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );
linepsrep = epsrep *(hterm + (0.3-r)* dhterm);
innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);
innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
innerepsrep = epsrep *(sigma / r)^8;
outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; 
epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;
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
            [
                0.005,
            ],
            list(self.potential.openmm_potential.getParticleParameters(0)),
        )
        self.assertListEqual(
            [
                0.65,
            ],
            list(self.potential.openmm_potential.getParticleParameters(1)),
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
<Force cutoff="2.5" energy="linpot + innerpot + outpot;&#x0A;linpot = step(0.3-r)*(linepsdep + linepsrep);&#x0A;linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );&#x0A;linepsrep = epsrep *(hterm + (0.3-r)* dhterm);&#x0A;innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);&#x0A;innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);&#x0A;innerepsrep = epsrep *(sigma / r)^8;&#x0A;outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; &#x0A;epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;&#x0A;" forceGroup="5" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="epsi"/>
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
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1=".005"/>
		<Particle param1=".005"/>
		<Particle param1=".005"/>
		<Particle param1=".65"/>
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

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """linpot + innerpot + outpot;
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );
linepsrep = epsrep *(hterm + (0.3-r)* dhterm);
innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);
innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
innerepsrep = epsrep *(sigma / r)^8;
outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; 
epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;
"""
        expected_dict = {
            "constants": {},
            "functional_form": func_form,
            "parameters": ["r"],
            "potential_type": ("DISPERSION", "OnebpaDispersionPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
