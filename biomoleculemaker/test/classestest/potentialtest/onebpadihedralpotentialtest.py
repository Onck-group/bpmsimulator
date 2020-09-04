# -*- coding: utf-8 -*-
"""
Script containing OnebpaAnglePotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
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
        
        
    def test__angle_type(self):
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