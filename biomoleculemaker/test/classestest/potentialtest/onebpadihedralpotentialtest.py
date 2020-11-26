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
from biomoleculemaker.classes.potential.onebpadihedralpotential import OnebpaDihedralPotential
import bpmparameterdata.onebpadata as onebpadata
from biomoleculemaker.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaDihedralPotentialTestCase(unittest.TestCase):
    """"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = OnebpaDihedralPotential()
        self.particle1 = Particle("LYS", 1)
        self.particle2 = Particle("LYS", 2)
        self.particle3 = Particle("LYS", 3)
        self.particle4 = Particle("PRO", 4)
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ('DIHEDRAL', 'OnebpaDihedralPotential')
        self.assertEqual(expected_value, self.potential.potential_type)
        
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
        self.potential.add_force(self.particle1, self.particle2, self.particle3, self.particle4)
        expected_force = """<?xml version="1.0" ?>
<Force energy="a1 * sin(theta) + a2 * cos(thetα) + a3 * sin(2 * thetα) + a4 * cos(2 * thetα)+&#x0A;a5 * sin(3 * thetα) + a6 * cos(3* thetα) + a7 * sin(4 * thetα) + a8 * cos(4 * thetα) + a9 * sin(5* thetα)+&#x0A;a10 * cos(5 * thetα) + a11 * sin(6 * thetα) + a12 * cos(6 * thetα) + a13" forceGroup="0" type="CustomTorsionForce" usesPeriodic="0" version="3">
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
		<Torsion p1="1" p2="2" p3="3" p4="4" param1=".04" param10="-.05" param11="0" param12="0" param13="15.13" param2="1.7" param3="-1.48" param4="-.03" param5="-.32" param6="-.28" param7=".03" param8="-.21" param9="-.02"/>
	</Torsions>
</Force>
"""
        self.assertMultiLineEqual(expected_force, mm.XmlSerializer.serialize(self.potential.openmm_potential))

    def test__torsion_parameters_resolver(self):
        """Test expected paramters are returned.

        Returns
        -------
        None.

        """
        expected_parameters = [0.04,  1.7 , -1.48, -0.03, -0.32, -0.28,  0.03, -0.21, -0.02,
                                -0.05, 0.  ,  0., 15.13 ]
        actual_parameters = self.potential._torsion_parameters_resolver(self.particle1, self.particle2, self.particle3, self.particle4)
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
        actual_line = self.potential.to_itp(particle1=Particle("MET", 1),
                                            particle2=Particle("PHE", 2),
                                            particle3=Particle("GLY", 3),
                                            particle4=Particle("LEU", 4))
        self.assertEqual(expected_line, actual_line)
        
        
    def test_angle_type(self):
        ""
        expected_value = 31
        actual_value = self.potential._dihedral_type(particle1=Particle("MET", 1),
                                            particle2=Particle("PHE", 2),
                                            particle3=Particle("GLY", 3),
                                            particle4=Particle("LEU", 4))
        self.assertEqual(expected_value, actual_value)
    def test__particle_class(self):
        ""
        self.assertEqual(1, self.potential._particle_class(Particle("GLY", 3)))
        
    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_dict ={'constants': {},
                        'functional_form': 'tabulated',
                        'parameters': ['phi'],
                        'potential_type': ('DIHEDRAL', 'OnebpaDihedralPotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
