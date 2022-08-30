# -*- coding: utf-8 -*-
"""
Script for 1BPA OpenMM forcefield creation tests.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import os
import unittest
import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgen
import bpmsimulator.information.onebpadata as onebpadata
from simtk import unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBPATestCase(unittest.TestCase):
    """Test Case to check information consistency."""

    onebpaffgen.update_openmm_element_definitions()

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """

    def test_resourcesexist(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        self.assertTrue(os.path.isfile(onebpaffgen.BASIC_FORCEFIELD_FILE))
        self.assertTrue(os.path.isfile(onebpaffgen.TORSION_FILE))

    def test_update_openmm_element_definitions(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        self.assertTrue(onebpaffgen.app.Element.getByAtomicNumber(1001))
        self.assertEqual(
            "ARG-1BPA", onebpaffgen.app.Element.getByAtomicNumber(1001).name
        )

    def test_element_name_from_residuecode(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        self.assertEqual("LYS-1BPA", onebpaffgen.element_name_from_residuecode("LYS"))

    def test_element_symbol_from_residueinitial(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        self.assertEqual("K1", onebpaffgen.element_symbol_from_residueinitial("K"))

    def test_create_forcefield(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        basic_forcefield = onebpaffgen.create_forcefield()
        self.assertNotEqual(None, basic_forcefield)

    def test_create_angle_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        angle_potential = onebpaffgen.create_angle_potential()
        self.assertEqual(1, angle_potential.getNumTabulatedFunctions())
        self.assertEqual(
            "angpotfunc(pottype,angle(p1,p2,p3))", angle_potential.getEnergyFunction()
        )

    def test_angle_potential_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        self.assertEqual(
            "angpotfunc(pottype,angle(p1,p2,p3))", onebpaffgen.angle_potential_form()
        )

    def test_create_2D_angle_function(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        angle_func = onebpaffgen.create_2D_angle_function().getFunctionParameters()
        self.assertEqual(6 * 18001, len(angle_func[2]))
        self.assertEqual(6, angle_func[0])
        self.assertEqual(18001, angle_func[1])

    def test_angle_table_data(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_keys = ["G", "GP", "P", "PP", "X", "XP"]
        data_points_per_type = 18001
        potential_information = onebpaffgen.angle_table_data()
        self.assertListEqual(expected_keys, sorted(potential_information.keys()))
        for key, potential_data in potential_information.items():
            with self.subTest(key=key):
                self.assertEqual(data_points_per_type, len(potential_data))

    def test_dihedral_potential_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """a1 * sin(theta) + a2 * cos(theta) + a3 * sin(2* theta) + a4 * cos(2*theta) + a5 * sin(3 * theta) + a6 * cos(3 * theta) + a7 * sin(4 * theta) + a8 * cos(4 * theta) + a9 * sin(5 * theta) + a10 * cos(5 * theta) + a11 * sin(6 * theta) + a12 * cos(6 * theta) + a13"""
        self.assertMultiLineEqual(expected_form, onebpaffgen.dihedral_potential_form())

    def test_dihedral_potential_parameters(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        dihedral_parameters = onebpaffgen.dihedral_potential_parameters()
        self.assertEqual(9, len(dihedral_parameters))
        dihedral_types = ["GG", "GP", "GX", "PG", "PP", "PX", "XG", "XP", "XX"]
        self.assertListEqual(dihedral_types, sorted(dihedral_parameters))
        expected_gg_parameters = {
            "a1": -0.05,
            "a2": 0.03,
            "a3": -0.2,
            "a4": 1.81,
            "a5": -0.06,
            "a6": -0.03,
            "a7": -0.12,
            "a8": 0.17,
            "a9": 0.03,
            "a10": -0.04,
            "a11": -0.01,
            "a12": 0.02,
            "a13": 14.96,
        }
        self.assertDictEqual(expected_gg_parameters, dihedral_parameters["GG"])

    def test_create_torsion_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        torsion_potential = onebpaffgen.create_torsion_potential()
        expected_xml = """<?xml version="1.0" ?>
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
	<Torsions/>
</Force>
"""
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(torsion_potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_tabulated_dihedral_potential_form(self):
        """Test expected information returned.


        Returns
        -------
        None.

        """
        expected_potential = "dihedpotfunc(pottype,-dihedral(p1,p2,p3,p4))"
        actual_potential = onebpaffgen.tabulated_dihedral_potential_form()
        self.assertEqual(expected_potential, actual_potential)

    def test_create_tabulated_torsion_potential(self):
        """Test expected information returned.


        Returns
        -------
        None.

        """
        dihedral_potential = onebpaffgen.create_tabulated_torsion_potential()
        self.assertEqual(1, dihedral_potential.getNumTabulatedFunctions())
        self.assertEqual(
            "dihedpotfunc(pottype,-dihedral(p1,p2,p3,p4))",
            dihedral_potential.getEnergyFunction(),
        )

    def test_coulombic_potential_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """step(r - 0.3) *potential;
    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z) """
        self.assertMultiLineEqual(expected_form, onebpaffgen.coloumbic_potential_form())

    def test_create_coulombic_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        potential = onebpaffgen.create_coulombic_potential(1.0)
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="5" energy="step(r - 0.3) *potential;&#x0A;    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;&#x0A;exponential = exp(r/z) " forceGroup="4" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="charge"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="1" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169688e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
		<Parameter default=".25" name="z"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles/>
	<Exclusions/>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_linear_dispersion_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """epsdepterm + epsrepterm ;
epsdepterm = epsilon * ( gterm + (0.3 -r)* dgterm );
epsrepterm = epsrep *(hterm + (0.3-r)* dhterm);
epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;
"""
        self.assertMultiLineEqual(expected_form, onebpaffgen.linear_dispersion_form())

    def test_create_linear_dispersion_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        potential = onebpaffgen.create_linear_dispersion_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff=".3" energy="epsdepterm + epsrepterm ;&#x0A;epsdepterm = epsilon * ( gterm + (0.3 -r)* dgterm );&#x0A;epsrepterm = epsrep *(hterm + (0.3-r)* dhterm);&#x0A;epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;&#x0A;" forceGroup="0" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="epsilon"/>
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
	<Particles/>
	<Exclusions/>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_inner_dispersion_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """step(r-0.3)*(psdepterm + epsrepterm);
epsdepterm = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
epsrepterm = epsrep *(sigma / r)^8;
epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;
"""
        self.assertMultiLineEqual(expected_form, onebpaffgen.inner_dispersion_form())

    def test_create_inner_dispersion_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        potential = onebpaffgen.create_inner_dispersion_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff=".6" energy="step(r-0.3)*(psdepterm + epsrepterm);&#x0A;epsdepterm = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);&#x0A;epsrepterm = epsrep *(sigma / r)^8;&#x0A;epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;&#x0A;" forceGroup="0" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="epsilon"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="10" name="epsrep"/>
		<Parameter default=".6" name="sigma"/>
		<Parameter default=".27" name="alpha"/>
		<Parameter default="13" name="epsHP"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles/>
	<Exclusions/>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_outer_dispersion_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """step(r-sigma) * potential;
    potential = (epsrep - epsilon)* (sigma/ r)^8; 
    epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;
"""
        self.assertMultiLineEqual(expected_form, onebpaffgen.outer_dispersion_form())

    def test_create_outer_dispersion_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        potential = onebpaffgen.create_outer_dispersion_potential()
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="2.5" energy="step(r-sigma) * potential;&#x0A;    potential = (epsrep - epsilon)* (sigma/ r)^8; &#x0A;    epsilon = epsHP * ((epsilon1 * epsilon2)^alpha)^0.5;&#x0A;" forceGroup="0" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="epsilon"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="10" name="epsrep"/>
		<Parameter default=".6" name="sigma"/>
		<Parameter default=".27" name="alpha"/>
		<Parameter default="13" name="epsHP"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles/>
	<Exclusions/>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_dispersion_potential_form(self):
        """Test expected information returned.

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
        self.assertMultiLineEqual(
            expected_form, onebpaffgen.dispersion_potentail_form()
        )

    def test_create_dispersion_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        potential = onebpaffgen.create_dispersion_potentail()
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
	<Particles/>
	<Exclusions/>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_nonbonded_potential_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """step(2.5-r)* dispersion + coulombic;
dispersion = linpot + innerpot + outpot;
linpot = step(0.3-r)*(linepsdep + linepsrep);
linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );
linepsrep = epsrep *(hterm + (0.3-r)* dhterm);
innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);
innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);
innerepsrep = epsrep *(sigma / r)^8;
outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; 
epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;
coulombic = step(r - 0.3) *cpotential;
cpotential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);
factor = 4 * pi * permittivity;
eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;
exponential = exp(r/z)
"""
        self.assertMultiLineEqual(expected_form, onebpaffgen.nonbonded_potential_form())

    def test_create_nonbonded_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        potential = onebpaffgen.create_nonbondedpotetial(1.0)
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="5" energy="step(2.5-r)* dispersion + coulombic;&#x0A;dispersion = linpot + innerpot + outpot;&#x0A;linpot = step(0.3-r)*(linepsdep + linepsrep);&#x0A;linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );&#x0A;linepsrep = epsrep *(hterm + (0.3-r)* dhterm);&#x0A;innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);&#x0A;innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);&#x0A;innerepsrep = epsrep *(sigma / r)^8;&#x0A;outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; &#x0A;epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;&#x0A;coulombic = step(r - 0.3) *cpotential;&#x0A;cpotential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;&#x0A;exponential = exp(r/z)&#x0A;" forceGroup="4" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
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
		<Parameter default="1" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169688e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
		<Parameter default=".25" name="z"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles/>
	<Exclusions/>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_cation_pi_potential_form(self):
        """Test expected information is returned.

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
        self.assertMultiLineEqual(expected_form, onebpaffgen.cation_pi_potential_form())

    def test_create_cation_pi_parameter_function(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
        func = onebpaffgen.create_cation_pi_parameter_function().getFunctionParameters()
        self.assertEqual(25, len(func[2]))
        self.assertEqual(5, func[0])
        self.assertEqual(5, func[1])

    def test_create_cation_pi_potential(self):
        """Test expected information is returned.

        Returns
        -------
        None.

        """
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
	<Particles/>
	<Exclusions/>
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
        potential = onebpaffgen.create_cation_pi_potential()
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)

    def test_bonded_force_details(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_dict = {
            "k": onebpadata.K_b * unit.kilojoule_per_mole / (unit.nanometer) ** 2,
            "bl": onebpadata.bl * unit.nanometer,
        }
        self.assertDictEqual(expected_dict, onebpaffgen.bonded_force_details())
