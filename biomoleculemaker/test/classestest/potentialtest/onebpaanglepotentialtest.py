# -*- coding: utf-8 -*-
"""
Script containing OnebpaAnglePotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from biomoleculemaker.classes.potential.onebpaanglepotential import OnebpaAnglePotential
import bpmparameterdata.onebpadata as onebpadata
from biomoleculemaker.classes.bead.particle import Particle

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
        
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ('ANGULAR', 'OnebpaAnglePotential')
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
        self.assertListEqual(["theta"], self.potential.parameters)
    def test_to_itp(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_line = "1 	 2 	 3 	 8 	 3 	 1"
        actual_line = self.potential.to_itp(particle1=Particle("MET", 1),
                                            particle2=Particle("PHE", 2),
                                            particle3=Particle("GLY", 3))
        self.assertEqual(expected_line, actual_line)
        
        
    def test__angle_type(self):
        ""
        expected_value = 3
        actual_value = self.potential._angle_type(particle1=Particle("MET", 1),
                                            particle2=Particle("PHE", 2),
                                            particle3=Particle("GLY", 3))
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
                        'parameters': ['theta'],
                        'potential_type': ('ANGULAR', 'OnebpaAnglePotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)