# -*- coding: utf-8 -*-
"""
Script containing OnebpaCationPiPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import simtk.openmm as mm
from bpmsimulator.classes.potential.onebpa.onebpacationpitpotential import (
    OnebpaCationPiPotential,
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
        self.potential = OnebpaCationPiPotential()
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
            "PHE",
            3,
            charge=onebpadata.DEFAULT_charge["F"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["F"],
        )

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("DISPERSION", "OnebpaCationPiPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.onebpa.OnebpaCationPiPotential()"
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
        expected_form = """epsilon * (linpot + outpot);
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = ( gterm + (0.3 -r)* dgterm );
linepsrep = (hterm + (0.3-r)* dhterm);
outpot = step(r-0.3) * (3*(sigma / r)^8 -4 * (sigma / r)^6);
epsilon = epscatpimap(epscat1, epscat2);
"""
        self.assertMultiLineEqual(expected_form, self.potential.functional_form)

    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["r", "epsilon_cp"], self.potential.parameters)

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
                0.0,
            ],
            list(self.potential.openmm_potential.getParticleParameters(0)),
        )
        self.assertListEqual(
            [
                2.0,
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
<Force cutoff="2.5" energy="epsilon * (linpot + outpot);&#x0A;linpot = step(0.3-r)*(linepsdep + linepsrep);&#x0A;linepsdep = ( gterm + (0.3 -r)* dgterm );&#x0A;linepsrep = (hterm + (0.3-r)* dhterm);&#x0A;outpot = step(r-0.3) * (3*(sigma / r)^8 -4 * (sigma / r)^6);&#x0A;epsilon = epscatpimap(epscat1, epscat2);&#x0A;" forceGroup="6" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="epscat"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default=".45" name="sigma"/>
		<Parameter default="-45.5625" name="gterm"/>
		<Parameter default="-911.2500000000003" name="dgterm"/>
		<Parameter default="76.88671875" name="hterm"/>
		<Parameter default="2050.312500000001" name="dhterm"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1="0"/>
		<Particle param1="0"/>
		<Particle param1="0"/>
		<Particle param1="2"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="0" p2="1"/>
		<Exclusion p1="1" p2="2"/>
		<Exclusion p1="2" p2="3"/>
	</Exclusions>
	<Functions>
		<Function name="epscatpimap" periodic="0" type="Continuous2DFunction" version="2" xmax="4" xmin="0" xsize="5" ymax="4" ymin="0" ysize="5">
			<Values>
				<Value v="0"/>
				<Value v="0"/>
				<Value v="1.79"/>
				<Value v="3.13"/>
				<Value v="4.26"/>
				<Value v="0"/>
				<Value v="0"/>
				<Value v="4.3"/>
				<Value v="5"/>
				<Value v="6.7"/>
				<Value v="1.79"/>
				<Value v="4.3"/>
				<Value v="0"/>
				<Value v="0"/>
				<Value v="0"/>
				<Value v="3.13"/>
				<Value v="5"/>
				<Value v="0"/>
				<Value v="0"/>
				<Value v="0"/>
				<Value v="4.26"/>
				<Value v="6.7"/>
				<Value v="0"/>
				<Value v="0"/>
				<Value v="0"/>
			</Values>
		</Function>
	</Functions>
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
        func_form = """epsilon * (linpot + outpot);
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = ( gterm + (0.3 -r)* dgterm );
linepsrep = (hterm + (0.3-r)* dhterm);
outpot = step(r-0.3) * (3*(sigma / r)^8 -4 * (sigma / r)^6);
epsilon = epscatpimap(epscat1, epscat2);
"""
        expected_dict = {
            "constants": {},
            "functional_form": func_form,
            "parameters": ["r", "epsilon_cp"],
            "potential_type": ("DISPERSION", "OnebpaCationPiPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
