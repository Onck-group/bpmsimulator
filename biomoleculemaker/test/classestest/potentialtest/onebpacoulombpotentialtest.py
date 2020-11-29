# -*- coding: utf-8 -*-
"""
Script containing OnebpaCoulombPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from biomoleculemaker.classes.potential.onebpacoulombpotential import OnebpaCoulombPotential
import bpmparameterdata.onebpadata as onebpadata
from biomoleculemaker.classes.bead.particle import Particle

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
        self.potential = OnebpaCoulombPotential(ion_concentration=150.0, temperature=300)
        self.particle1 = Particle("LYS", 1, charge=onebpadata.charge["K"], hydrophobicity=onebpadata.HP_dict["K"])
        self.particle2 = Particle("LYS", 2, charge=onebpadata.charge["K"], hydrophobicity=onebpadata.HP_dict["K"])
        self.particle3 = Particle("LYS", 3, charge=onebpadata.charge["K"], hydrophobicity=onebpadata.HP_dict["K"])
        self.particle4 = Particle("PRO", 4, charge=onebpadata.charge["P"], hydrophobicity=onebpadata.HP_dict["P"])
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ('COULOMBIC', 'OnebpaCoulombPotential')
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
        expected_form = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 )/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z) ;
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
        self.assertListEqual([1.0,], list(self.potential.openmm_potential.getParticleParameters(0)))
        self.assertListEqual([0.0,], list(self.potential.openmm_potential.getParticleParameters(1)))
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
    potential = ((charge1 * charge2 )/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z) ;
"""
        expected_dict ={'constants': {},
                        'functional_form': func_form, 
                        'parameters': ['r'],
                        'potential_type': ('COULOMBIC', 'OnebpaCoulombPotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)