# -*- coding: utf-8 -*-
"""
Script containing ThreeBPNMonomer class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
import bpmsimulator.information.threebpndata as threebpndata
from openmm import unit
from openmm.vec3 import Vec3

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class ThreeSPNMonomerTestCase(unittest.TestCase):
    """Test case for 3SPN monomer class."""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.particle_positions = np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]])
        self.phosphase_particle = Particle("NP", bead_id=0, position=self.particle_positions[0],
                                  mass=threebpndata.BEAD_MASSES["NP"],
                                  charge=threebpndata.BEAD_CHARGES["NP"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NP"],
                                  element="NP1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
        self.sugar_particle = Particle("NR", 1,  position=self.particle_positions[1],
                                  mass=threebpndata.BEAD_MASSES["NR"],
                                  charge=threebpndata.BEAD_CHARGES["NR"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NR"],
                                  element="NR1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
        self.base_particle = Particle("NA", 2, position=self.particle_positions[2],
                                  mass=threebpndata.BEAD_MASSES["NA"],
                                  charge=threebpndata.BEAD_CHARGES["NA"],
                                  diameter=threebpndata.BEAD_DIAMETERS["NA"],
                                  element="NA1",
                                  hydrophobicity=threebpndata.BEAD_EPSILON)
        self.monomer = ThreebpnMonomer.from_position_array("DA", self.particle_positions, 1)
        self.translated_positions = np.array([[0.0,0.0,5.0],
                                  [0.0,0.0, 8.9],
                                  [4.5,0.0, 5.0]])
        self.rotated_positions = np.array([[0.0,0.0,0.0],
                                  [0.0,0.0, -3.9],
                                  [-4.5,0.0, 0.0]])
        self.rotated_monomer = ThreebpnMonomer.from_position_array("DA", self.rotated_positions, 1)
        self.translated_monomer = ThreebpnMonomer.from_position_array("DA", self.translated_positions, 1)
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(np.array([0,1,0]), 180)
        self.copied_monomer = ThreebpnMonomer.from_position_array("DA", self.particle_positions, 1, bead_start_index=3)
        self.no_p_particle_positions = np.array([
                                  [0.0,0.0, 3.9],
                                  [4.5,0.0, 0.0]])
        self.monomer_no_p = ThreebpnMonomer.from_position_array("DA", self.no_p_particle_positions, 1)
    def test_id(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(1, self.monomer.monomer_id)
        self.assertEqual("3spn", self.monomer.monomer_type)
    def test_beads(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_beads = [self.phosphase_particle,
                          self.sugar_particle,
                          self.base_particle]
        self.assertListEqual(expected_beads, self.monomer.beads)
    def test_phosphate_bead(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.phosphase_particle, self.monomer.phosphate_bead)
    def test_sugar_bead(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.sugar_particle, self.monomer.sugar_bead)
    def test_base_bead(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        LOGGER.info("actual base bead %s", str(self.monomer.base_bead.serialize()))
        LOGGER.info("expected base bead %s", str(self.base_particle.serialize()))
        self.assertEqual(self.base_particle, self.monomer.base_bead)
    def test_ordered_beads(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_beads = [self.phosphase_particle,
                          self.sugar_particle,
                          self.base_particle]
        self.assertListEqual(expected_beads, self.monomer.ordered_beads)
    def test_masses(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_masses = {0: 100.0,
                           1: 100.0,
                           2:100.0}
        self.assertDictEqual(expected_masses, self.monomer.masses)
    def test_ordered_masses(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_masses = [100.0, 100.0, 100.0]
        np.testing.assert_allclose(self.monomer.ordered_masses, expected_masses)
    def test_positions(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_positions = {0:self.particle_positions[0],
                              1:self.particle_positions[1],
                              2: self.particle_positions[2]}
        
        actual_dict = self.monomer.positions
        for key, value in actual_dict.items():
            with self.subTest(key=key):
                np.testing.assert_allclose(value, expected_positions[key])
    def test_ordered_positions(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose(self.monomer.ordered_positions, self.particle_positions)
    def test_ordered_positions_as_quantities(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_quantities = [unit.Quantity(value=Vec3(0.0, 0.0, 0.0), unit=unit.angstrom),
                               unit.Quantity(value=Vec3(0.0, 0.0, 3.9), unit=unit.angstrom),
                               unit.Quantity(value=Vec3(4.5, 0.0, 0.0), unit=unit.angstrom),]
        self.assertListEqual(expected_quantities, self.monomer.ordered_positions_as_quantities)
    def test_core_position(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose([1.5, 0., 1.3], self.monomer.core_position, rtol=1e-5)
    def test_centre_of_mass(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose([1.5, 0. , 1.3], self.monomer.centre_of_mass, rtol=1e-5)
    def test_geometric_centroid(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose([1.5, 0. , 1.3], self.monomer.geometric_centroid, rtol=1e-5)
    def test_translate(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        translated_monomer = self.monomer.translate(np.array([0,0,5.0]))
        self.assertEqual(self.translated_monomer, translated_monomer)
    def test_translate_self(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.monomer.translate_self(np.array([0,0,5.0]))
        self.assertEqual(self.translated_monomer, self.monomer)
    def test_rotate(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        rotated_monomer = self.monomer.rotate(self.rotation_matrix)
        LOGGER.info("rotated_monomer: %s", rotated_monomer.serialize())
        LOGGER.info("expected rotated_monomer: %s", self.rotated_monomer.serialize())
        self.assertEqual(self.rotated_monomer, rotated_monomer)
    def test_rotate_self(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.monomer.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_monomer, self.monomer)
    def test_create_copy(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        copy = self.monomer.create_copy(1, None, 3)
        self.assertEqual(self.copied_monomer, copy)
    def test_to_pdb(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_lines = """ATOM      1  NP  DA      2       0.000   0.000   0.000  1.00  0.00
ATOM      2  NR  DA      2       0.000   0.000   3.900  1.00  0.00
ATOM      3  NA  DA      2       4.500   0.000   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_lines, self.monomer.to_pdb())
    def test_to_itp(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_itp_lines = """1 	 NP 	 2 	 DA 	 NP 	 1
2 	 NR 	 2 	 DA 	 NR 	 2
3 	 NA 	 2 	 DA 	 NA 	 3"""
        self.assertMultiLineEqual(expected_itp_lines, self.monomer.to_itp())
    def test_serialize(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {'beads': {0: {'charge': -1.0,
                                       'mass': 100.0, 
                                       'id': 0,
                                       'name': 'NP',
                                       'position': np.array([0.0  , 0.0, 0.   ]),
                                       'diameter': 0.6},
                                   1: {'charge': 0,
                                       'mass': 100.0, 
                                       'id': 1,
                                       'name': 'NR',
                                       'position': np.array([0.0  , 0.0, 3.9]),
                                       'diameter': 0.6},
                                   2: {'charge': 0,
                                       'mass': 100.0,
                                       'id': 2,
                                       'name': 'NA',
                                       'position': np.array([4.5, 0. , 0. ]),
                                       'diameter': 0.6}},
                         'chain_position': 1,
                         'monomer ID': 1,
                         'residue': 'DA',
                         "internal_bonds":None}
        actual_dict = self.monomer.serialize()

        for key,value in actual_dict.items():
            if key == "beads":
                self.assertListEqual([0,1,2], list(value.keys()))
                for id_key, bead_value in value.items():
                    for particle_key, particle_value in bead_value.items():
                        with self.subTest(i=particle_key):
                            if particle_key == 'position':
                                np.testing.assert_allclose(particle_value, expected_dict[key][id_key][particle_key])
                            else:
                                self.assertEqual(expected_dict[key][id_key][particle_key],
                                                 particle_value)
            else:
                self.assertEqual(expected_dict[key], value)
    def test_no_p(self):
        """Test expected information is reutrned for no P monomer.

        Returns
        -------
        None.

        """
        expected_lines = """ATOM      1  NR  DA      2       0.000   0.000   3.900  1.00  0.00
ATOM      2  NA  DA      2       4.500   0.000   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_lines, self.monomer_no_p.to_pdb())
        expected_itp_lines = """1 	 NR 	 2 	 DA 	 NR 	 1
2 	 NA 	 2 	 DA 	 NA 	 2"""
        self.assertMultiLineEqual(expected_itp_lines, self.monomer_no_p.to_itp())
            