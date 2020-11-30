# -*- coding: utf-8 -*-
"""
Script containing OnebpaDispersionPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from biomoleculemaker.classes.potential.onebpadispersionpotential import OnebpaDispersionPotential
import bpmparameterdata.onebpadata as onebpadata
from biomoleculemaker.classes.bead.particle import Particle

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
        expected_value = ('DISPERSION', 'OnebpaDispersionPotential')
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
        expected_form = """linpot + innerpot + outpot;
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );
linepsrep = epsrep *(hterm + (0.3-r)* dhterm);
innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);
innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
innerepsrep = epsrep *(sigma / r)^8;
outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; 
epsilon = ((epsilon1 * epsilon2)^alpha)^0.5;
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
        self.assertListEqual([0.0005,], list(self.potential.openmm_potential.getParticleParameters(0)))
        self.assertListEqual([0.65,], list(self.potential.openmm_potential.getParticleParameters(1)))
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
epsilon = ((epsilon1 * epsilon2)^alpha)^0.5;
"""
        expected_dict ={'constants': {},
                        'functional_form': func_form, 
                        'parameters': ['r'],
                        'potential_type': ('DISPERSION', 'OnebpaDispersionPotential')}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)