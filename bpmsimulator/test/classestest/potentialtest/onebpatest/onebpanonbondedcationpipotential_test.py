# -*- coding: utf-8 -*-
"""
Script containing OnebpaNonbondedPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import simtk.openmm as mm
from bpmsimulator.classes.potential.onebpa.onebpanonbondedcationpipotential import OnebpaNonbondedCationPiPotential
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpanonbondedPotentialTestCase(unittest.TestCase):
    """"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[3]
        self.example_file = (parent_directory / "resources/onebpa/onebpaforcefield.itp").absolute().as_posix()
        self.expected_file = (parent_directory / "resources/onebpa/onebpanonbonded.xvg").absolute().as_posix()
        self.expected_catpi_file = (parent_directory / "resources/onebpa/onebpacatpinonbonded.xvg").absolute().as_posix()
        self.actual_filename = "nonbondedtable.xvg"
        self.cat_pi_filename = "nonbondedtable_RK_FYW.xvg"
        self.potential = OnebpaNonbondedCationPiPotential(150,300)
        self.particle1 = Particle("LYS", 1, charge=onebpadata.DEFAULT_charge["K"], hydrophobicity=onebpadata.DEFAULT_HP_dict["K"])
        self.particle2 = Particle("LYS", 2, charge=onebpadata.DEFAULT_charge["K"], hydrophobicity=onebpadata.DEFAULT_HP_dict["K"])
        self.particle3 = Particle("LYS", 3, charge=onebpadata.DEFAULT_charge["K"], hydrophobicity=onebpadata.DEFAULT_HP_dict["K"])
        self.particle4 = Particle("PRO", 4, charge=onebpadata.DEFAULT_charge["P"], hydrophobicity=onebpadata.DEFAULT_HP_dict["P"])
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)
        if os.path.isfile(self.cat_pi_filename):
            os.remove(self.cat_pi_filename)
    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = """potential.onebpa.OnebpaNonbondedCationPiPotential(150, 300,
    hydrophobicities={'A': 0.7, 'R': 0.005, 'N': 0.33, 'D': 0.005, 'C': 0.68, 'Q': 0.64, 'E': 0.005, 'G': 0.41, 'H': 0.53, 'I': 0.98, 'L': 1.0, 'K': 0.005, 'M': 0.78, 'F': 1.0, 'P': 0.65, 'S': 0.45, 'T': 0.51, 'W': 0.96, 'Y': 0.82, 'V': 0.94},
    charges={'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'Q': 0, 'E': -1, 'G': 0, 'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0},
    repulsions={'A': 10, 'R': 10, 'N': 10, 'D': 10, 'C': 10, 'Q': 10, 'E': 10, 'G': 10, 'H': 10, 'I': 10, 'L': 10, 'K': 10, 'M': 10, 'F': 10, 'P': 10, 'S': 10, 'T': 10, 'W': 10, 'Y': 10, 'V': 10},
    alpha=0.27,
    hydrophobic_strength=13,
    electrostatic_pairs=False,
    electrostatic_interactions={'RR': {'C6': 10, 'C12': 10}, 'RK': {'C6': 10, 'C12': 10}, 'RD': {'C6': 10, 'C12': 10}, 'RE': {'C6': 10, 'C12': 10}, 'KK': {'C6': 10, 'C12': 10}, 'KD': {'C6': 10, 'C12': 10}, 'KE': {'C6': 10, 'C12': 10}, 'DD': {'C6': 10, 'C12': 10}, 'DE': {'C6': 10, 'C12': 10}, 'EE': {'C6': 10, 'C12': 10}, 'RNP': {'C6': 10, 'C12': 10}, 'KNP': {'C6': 10, 'C12': 10}, 'DNP': {'C6': 10, 'C12': 10}, 'ENP': {'C6': 10, 'C12': 10}, 'NPNP': {'C6': 10, 'C12': 10}},
    catpi={'RF': 4.3, 'RY': 5.0, 'RW': 6.7, 'KF': 1.79, 'KY': 3.13, 'KW': 4.26},
    r_catpi=0.45)"""
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)
    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("NONBONDED", "OnebpaNonbondedCationPiPotential")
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
        expected_form = """"""
        self.assertMultiLineEqual(expected_form, self.potential.functional_form)
    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["r"], self.potential.parameters)
    @unittest.skip("Not implemented openmm interface")
    def test_openmm_potential(self):
        """Test expected potential is set.

        Returns
        -------
        None.

        """
        self.assertTrue(self.potential.openmm_potential is not None)
    @unittest.skip("Not implemented openmm interface")
    def test_add_force(self):
        """Test expected force is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.particle1)
        self.potential.add_force(self.particle4)
        self.assertListEqual([0.005,1.0], list(self.potential.openmm_potential.getParticleParameters(0)))
        self.assertListEqual([0.65,0.0], list(self.potential.openmm_potential.getParticleParameters(1)))
    @unittest.skip("Not implemented openmm interface")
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
<Force cutoff="5" energy="step(2.5-r)* dispersion + coulombic;&#x0A;dispersion = linpot + innerpot + outpot;&#x0A;linpot = step(0.3-r)*(linepsdep + linepsrep);&#x0A;linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );&#x0A;linepsrep = epsrep *(hterm + (0.3-r)* dhterm);&#x0A;innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);&#x0A;innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);&#x0A;innerepsrep = epsrep *(sigma / r)^8;&#x0A;outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; &#x0A;epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;&#x0A;coulombic = step(r - 0.3) *cpotential;&#x0A;cpotential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;&#x0A;exponential = exp(r/z)&#x0A;" forceGroup="4" method="2" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="epsi"/>
		<Parameter name="charge"/>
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
		<Parameter default="1.2732761593863513" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169685e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
		<Parameter default=".25" name="z"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".65" param2="0"/>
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
        self.assertMultiLineEqual(expected_xml, mm.XmlSerializer.serialize(self.potential.openmm_potential))
    def test_initialise_globalparameters(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        self.assertEqual(None, self.potential.initalise_globalparameters())
    def test_create_bead_itp_contents(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        expected_contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
A 	 A 	 124 	 0 	 A  	 1.180646E+01  	 1.000000E+01 
R 	 R 	 124 	 1 	 A  	 3.109319E+00  	 1.000000E+01 
N 	 N 	 124 	 0 	 A  	 9.637006E+00  	 1.000000E+01 
D 	 D 	 124 	 -1 	 A  	 3.109319E+00  	 1.000000E+01 
C 	 C 	 124 	 0 	 A  	 1.171442E+01  	 1.000000E+01 
Q 	 Q 	 124 	 0 	 A  	 1.152423E+01  	 1.000000E+01 
E 	 E 	 124 	 -1 	 A  	 3.109319E+00  	 1.000000E+01 
G 	 G 	 124 	 0 	 A  	 1.021868E+01  	 1.000000E+01 
H 	 H 	 124 	 0 	 A  	 1.095211E+01  	 1.000000E+01 
I 	 I 	 124 	 0 	 A  	 1.292928E+01  	 1.000000E+01 
L 	 L 	 124 	 0 	 A  	 1.300000E+01  	 1.000000E+01 
K 	 K 	 124 	 1 	 A  	 3.109319E+00  	 1.000000E+01 
M 	 M 	 124 	 0 	 A  	 1.215651E+01  	 1.000000E+01 
F 	 F 	 124 	 0 	 A  	 1.300000E+01  	 1.000000E+01 
P 	 P 	 124 	 0 	 A  	 1.157257E+01  	 1.000000E+01 
S 	 S 	 124 	 0 	 A  	 1.047878E+01  	 1.000000E+01 
T 	 T 	 124 	 0 	 A  	 1.083895E+01  	 1.000000E+01 
W 	 W 	 124 	 0 	 A  	 1.285750E+01  	 1.000000E+01 
Y 	 Y 	 124 	 0 	 A  	 1.232177E+01  	 1.000000E+01 
V 	 V 	 124 	 0 	 A  	 1.278462E+01  	 1.000000E+01 


[ nonbond_params ]
; i    j    func   C    A

R 	 F 	 1 	 4.300000E+00 	 4.300000E+00 
R 	 Y 	 1 	 5.000000E+00 	 5.000000E+00 
R 	 W 	 1 	 6.700000E+00 	 6.700000E+00 
K 	 F 	 1 	 1.790000E+00 	 1.790000E+00 
K 	 Y 	 1 	 3.130000E+00 	 3.130000E+00 
K 	 W 	 1 	 4.260000E+00 	 4.260000E+00 

"""
        actual_contents = self.potential.create_bead_itp_contents()
        self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_tabulated_nonbonded_potentials(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        actual_filename = self.potential.create_tabulated_nonbonded_potentials(self.actual_filename, ion_conc=150, 
                                                                               temperature=300, 
                                                                               sigma=0.6)
        self.assertEqual(actual_filename, self.actual_filename)
        self.assertTrue(pathlib.Path(self.cat_pi_filename).is_file())
        with open(self.actual_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
        with open(self.cat_pi_filename, "r") as act_file:
            actual_contents = act_file.read()
            with open(self.expected_catpi_file, "r") as exp_file:
                expected_contents = exp_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """"""
        expected_dict ={'constants': {},
                        'functional_form': func_form, 
                        'parameters': ['r'],
                        'potential_type': ("NONBONDED", "OnebpaNonbondedCationPiPotential")}
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
