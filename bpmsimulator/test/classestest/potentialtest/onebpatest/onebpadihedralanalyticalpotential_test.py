# -*- coding: utf-8 -*-
"""
Script containing OnebpaAnglePotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
import simtk.openmm as mm
from bpmsimulator.classes.potential.onebpa.onebpadihedralanalyticpotential import (
    OnebpaDihedralAnalyticPotential,
)
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaDihedralAnalyticalPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = OnebpaDihedralAnalyticPotential()
        self.particle1 = Particle("LYS", 0)
        self.particle2 = Particle("LYS", 1)
        self.particle3 = Particle("LYS", 2)
        self.particle4 = Particle("PRO", 3)

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("DIHEDRAL", "OnebpaDihedralPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.onebpa.OnebpaDihedralAnalyticPotential()"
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
        self.assertEqual("tabulated", self.potential.functional_form)

    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["phi"], self.potential.parameters)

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
        self.maxDiff = None
        self.potential.add_force(
            self.particle1, self.particle2, self.particle3, self.particle4
        )
        expected_force = """<?xml version="1.0" ?>
<Force energy="a1 * sin(theta) + a2 * cos(theta) + a3 * sin(2* theta) + a4 * cos(2*theta) + a5 * sin(3 * theta) + a6 * cos(3 * theta) + a7 * sin(4 * theta) + a8 * cos(4 * theta) + a9 * sin(5 * theta) + a10 * cos(5 * theta) + a11 * sin(6 * theta) + a12 * cos(6 * theta) + a13" forceGroup="3" name="CustomTorsionForce" type="CustomTorsionForce" usesPeriodic="0" version="3">
	<PerTorsionParameters>
		<Parameter name="a1"/>
		<Parameter name="a2"/>
		<Parameter name="a3"/>
		<Parameter name="a4"/>
		<Parameter name="a5"/>
		<Parameter name="a6"/>
		<Parameter name="a7"/>
		<Parameter name="a8"/>
		<Parameter name="a9"/>
		<Parameter name="a10"/>
		<Parameter name="a11"/>
		<Parameter name="a12"/>
		<Parameter name="a13"/>
	</PerTorsionParameters>
	<GlobalParameters/>
	<EnergyParameterDerivatives/>
	<Torsions>
		<Torsion p1="0" p2="1" p3="2" p4="3" param1=".04" param10="-.05" param11="0" param12="0" param13="15.13" param2="1.7" param3="-1.48" param4="-.03" param5="-.32" param6="-.28" param7=".03" param8="-.21" param9="-.02"/>
	</Torsions>
</Force>
"""
        self.assertMultiLineEqual(
            expected_force, mm.XmlSerializer.serialize(self.potential.openmm_potential)
        )

    def test__torsion_parameters_resolver(self):
        """Test expected paramters are returned.

        Returns
        -------
        None.

        """
        expected_parameters = [
            0.04,
            1.7,
            -1.48,
            -0.03,
            -0.32,
            -0.28,
            0.03,
            -0.21,
            -0.02,
            -0.05,
            0.0,
            0.0,
            15.13,
        ]
        actual_parameters = self.potential._torsion_parameters_resolver(
            self.particle1, self.particle2, self.particle3, self.particle4
        )
        np.testing.assert_allclose(actual_parameters, expected_parameters)

    def test_initialise_globalparameters(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        self.assertEqual(None, self.potential.initalise_globalparameters())

    def test_to_itp(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_line = "1 	 2 	 3 	 4 	 8 	 31 	 1"
        actual_line = self.potential.to_itp(
            particle1=Particle("MET", 0),
            particle2=Particle("PHE", 1),
            particle3=Particle("GLY", 2),
            particle4=Particle("LEU", 3),
        )
        self.assertEqual(expected_line, actual_line)

    def test_angle_type(self):
        """"""
        expected_value = 31
        actual_value = self.potential._dihedral_type(
            particle1=Particle("MET", 0),
            particle2=Particle("PHE", 1),
            particle3=Particle("GLY", 2),
            particle4=Particle("LEU", 3),
        )
        self.assertEqual(expected_value, actual_value)

    def test__particle_class(self):
        """"""
        self.assertEqual(1, self.potential._particle_class(Particle("GLY", 2)))

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_dict = {
            "constants": {},
            "functional_form": "tabulated",
            "parameters": ["phi"],
            "potential_type": ("DIHEDRAL", "OnebpaDihedralPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
