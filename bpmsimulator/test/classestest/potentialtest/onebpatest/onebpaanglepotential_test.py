# -*- coding: utf-8 -*-
"""
Script containing OnebpaAnglePotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaAnglePotentialTestCase(unittest.TestCase):
    """"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.potential = OnebpaAnglePotential()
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
        expected_value = ('ANGULAR', 'OnebpaAnglePotential')
        self.assertEqual(expected_value, self.potential.potential_type)
    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = "potential.onebpa.OnebpaAnglePotential()"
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
        self.assertListEqual(["theta"], self.potential.parameters)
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
        self.potential.add_force(self.particle1, self.particle2, self.particle3)
        self.potential.add_force(self.particle2, self.particle3, self.particle4)
        self.assertListEqual([(1, 2, 3), (2.0,)], self.potential.openmm_potential.getBondParameters(0))
        self.assertListEqual([(2, 3, 4), (5.0,)], self.potential.openmm_potential.getBondParameters(1))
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
        expected_line = "1 	 2 	 3 	 8 	 3 	 1"
        actual_line = self.potential.to_itp(particle1=Particle("MET", 0),
                                            particle2=Particle("PHE", 1),
                                            particle3=Particle("GLY", 2))
        self.assertEqual(expected_line, actual_line)
        
        
    def test__angle_type(self):
        ""
        expected_value = 3
        actual_value = self.potential._angle_type(particle1=Particle("MET", 0),
                                            particle2=Particle("PHE", 1),
                                            particle3=Particle("GLY", 2))
        self.assertEqual(expected_value, actual_value)
    def test__particle_class(self):
        ""
        self.assertEqual(1, self.potential._particle_class(Particle("GLY", 2)))
        
    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_dict ={'constants': {},
                        'functional_form': 'tabulated',
                        'parameters': ['theta'],
                        'potential_type': ('ANGULAR', 'OnebpaAnglePotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)