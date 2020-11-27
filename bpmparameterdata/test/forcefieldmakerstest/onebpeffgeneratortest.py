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
import bpmparameterdata.forcefieldmakers.onebpaffgenerator as onebpaffgen
import bpmparameterdata.onebpadata as onebpadata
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
        self.assertEqual("ARG-1BPA", onebpaffgen.app.Element.getByAtomicNumber(1001).name)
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
        self.assertEqual("angpotfunc(pottype,angle(p1,p2,p3))", angle_potential.getEnergyFunction())
    def test_angle_potential_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        self.assertEqual("angpotfunc(pottype,angle(p1,p2,p3))", onebpaffgen.angle_potential_form())
    def test_create_2D_angle_function(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        angle_func = onebpaffgen.create_2D_angle_function().getFunctionParameters()
        self.assertEqual(6*18001, len(angle_func[2]))
        self.assertEqual(6, angle_func[0])
        self.assertEqual(18001, angle_func[1])
    def test_angle_table_data(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_keys = ['G', 'GP', 'P', 'PP', 'X', 'XP']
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
        expected_form = """a1 * sin(theta) + a2 * cos(thetα) + a3 * sin(2 * thetα) + a4 * cos(2 * thetα)+
a5 * sin(3 * thetα) + a6 * cos(3* thetα) + a7 * sin(4 * thetα) + a8 * cos(4 * thetα) + a9 * sin(5* thetα)+
a10 * cos(5 * thetα) + a11 * sin(6 * thetα) + a12 * cos(6 * thetα) + a13"""
        self.assertMultiLineEqual(expected_form, onebpaffgen.dihedral_potential_form())
    def test_dihedral_potential_parameters(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        dihedral_parameters = onebpaffgen.dihedral_potential_parameters()
        self.assertEqual(9, len(dihedral_parameters))
        dihedral_types = ['GG', 'GP', 'GX', 'PG', 'PP', 'PX', 'XG', 'XP', 'XX']
        self.assertListEqual(dihedral_types, sorted(dihedral_parameters))
        expected_gg_parameters = {'a1': -0.05,
 'a2': 0.03,
 'a3': -0.2,
 'a4': 1.81,
 'a5': -0.06,
 'a6': -0.03,
 'a7': -0.12,
 'a8': 0.17,
 'a9': 0.03,
 'a10': -0.04,
 'a11': -0.01,
 'a12': 0.02,
 'a13': 14.96}
        self.assertDictEqual(expected_gg_parameters, dihedral_parameters["GG"])
    def test_create_torsion_potential(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        torsion_potential = onebpaffgen.create_torsion_potential()
        expected_xml = """<?xml version="1.0" ?>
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
	<Torsions/>
</Force>
"""
        actual_xml = onebpaffgen.mm.XmlSerializer.serialize(torsion_potential)
        self.assertMultiLineEqual(expected_xml, actual_xml)
    @unittest.skip("More understanding needed")
    def test_non_bonded_potential_form(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_form = """expected"""
        self.assertMultiLineEqual(expected_form, onebpaffgen.non_bonded_potential_form())
    def test_bonded_force_details(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        expected_dict = {"k":onebpadata.K_b * unit.kilojoule_per_mole/ (unit.nanometer)**2,
                         "bl":onebpadata.bl * unit.nanometer}
        self.assertDictEqual(expected_dict, onebpaffgen.bonded_force_details())
    @unittest.skip("Empty stub for new methods yet to be created.")
    def test_(self):
        """Test expected information returned.

        Returns
        -------
        None.

        """
        self.fail("not implemented")
