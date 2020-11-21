# -*- coding: utf-8 -*-
"""
Script containing OneBPAMonomer class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import numpy as np
from biomoleculemaker.classes.bead.particle import Particle
from biomoleculemaker.classes.monomer.onebpamonomer import OnebpaMonomer

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OneBPAMonomerTestCase(unittest.TestCase):
    """"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.monomer = OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 3, 3)
    def test_id(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        self.assertEqual(3, self.monomer.monomer_id)
    def test_beads(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_beads = [Particle("GLY", 3, position=[5.7,3.291,0.0],mass=124,
                                   charge=0)]
        actual_beads = self.monomer.beads
        LOGGER.info("actual_bead: %s", actual_beads[0].serialize())
        LOGGER.info("expected_bead: %s", expected_beads[0].serialize())
        self.assertEqual(expected_beads[0], actual_beads[0])
        self.assertListEqual(expected_beads, actual_beads)
    def test_positions(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_dict = {3:np.array([5.7  , 3.291, 0.   ])}
        actual_dict = self.monomer.positions
        for key, value in actual_dict.items():
            with self.subTest(key=key):
                np.testing.assert_allclose(value, expected_dict[key])
    def test_core_position(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        np.testing.assert_allclose([5.700, 3.291, 0.0], self.monomer.core_position)
    def test_to_pdb(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_pdb_line = "ATOM      3  G   GLY     3       5.700   3.291   0.000  1.00  0.00"
        actual_line  = self.monomer.to_pdb()
        self.assertEqual(expected_pdb_line, actual_line)
    def test_to_top(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_top_line = "3 	 G 	 3 	 GLY 	 G 	 3"
        actual_line = self.monomer.to_top()
        self.assertEqual(expected_top_line, actual_line)
    def test_serialize(self):
        """Test expected property value.

        Returns
        -------
        None.

        """
        expected_dict = {'beads': {3: {'charge': 0,
                                       'mass': 124,
                                       'id': 3,
                                       'name': 'GLY',
                                       'position': np.array([5.7  , 3.291, 0.   ]),
                                       'diameter': 0.6}},
                         'chain_position': 3,
                         'monomer ID': 3,
                         'residue': 'GLY',
                         "internal_bonds":None}
        actual_dict = self.monomer.serialize()

        for key,value in actual_dict.items():
            if key == "beads":
                self.assertListEqual([3], list(value.keys()))
                for particle_key, particle_value in value[3].items():
                    with self.subTest(i=particle_key):
                        if particle_key == 'position':
                            np.testing.assert_allclose(particle_value, expected_dict[key][3][particle_key])
                        else:
                            self.assertEqual(expected_dict[key][3][particle_key],
                                             particle_value)
            else:
                self.assertEqual(expected_dict[key], value)
        