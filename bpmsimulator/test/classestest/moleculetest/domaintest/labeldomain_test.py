# -*- coding: utf-8 -*-
"""
Script containing LabelDomain class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import copy
import networkx as nx
import numpy as np
from openmm import unit
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.molecule.domain.labeldomain import (
    LabelDomain,
    DEFAULT_POTENTIALS,
)

from bpmsimulator.information import labeldata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


class LabelDomainTestCase(unittest.TestCase):
    """Test case for LabelDomain class."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        position_array_ALEXA = {
            "S1": [6.429, 1.404, 0.830],
            "F": [3.011, 0.044, -0.260],
            "A": [-1.955, 1.173, -0.366],
            "M": [-6.145, -0.596, 0.521],
            "S2": [5.648, -2.815, -0.102],
            }
        
        self.beads = {
            0: Particle("DS", bead_id=0,
                        position=position_array_ALEXA["S1"], mass=labeldata.BEAD_MASSES["DS"],
                        charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
            1: Particle("DS", bead_id=1,
                        position=position_array_ALEXA["S2"], mass=labeldata.BEAD_MASSES["DS"],
                        charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
            2: Particle("DF", bead_id=2,
                        position=position_array_ALEXA["F"], mass=labeldata.BEAD_MASSES["DF"],
                        charge=labeldata.BEAD_CHARGES["DF"],diameter=labeldata.BEAD_DIAMETERS["DF"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DF"],unit=unit.nanometer),
            3: Particle("DA", bead_id=3,
                        position=position_array_ALEXA["A"], mass=labeldata.BEAD_MASSES["DA"],
                        charge=labeldata.BEAD_CHARGES["DA"],diameter=labeldata.BEAD_DIAMETERS["DA"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DA"],unit=unit.nanometer),
            4: Particle("DM", bead_id=4,
                        position=position_array_ALEXA["M"], mass=labeldata.BEAD_MASSES["DM"],
                        charge=labeldata.BEAD_CHARGES["DM"],diameter=labeldata.BEAD_DIAMETERS["DM"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DM"],unit=unit.nanometer),
            
        }
        self.domainbondmap = DomainBondMap(adjecency_rep={0:{1:{}, 2:{}},
                                                          1:{ 2:{},},
                                                          2:{3:{}},
                                                     3:{4:{}}})
        
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 0, 1]), 180
        )
        
        rotated_array =  {
        "S1": [-6.429, -1.404, 0.830],
        "F": [-3.011, -0.044, -0.260],
        "A": [1.955, -1.173, -0.366],
        "M": [6.145, 0.596, 0.521],
        "S2": [-5.648, 2.815, -0.102],
        }
        
        self.potentials = copy.deepcopy(DEFAULT_POTENTIALS)
        
        self.rotated_beads = {
            0: Particle("DS", bead_id=0,
                        position=rotated_array["S1"], mass=labeldata.BEAD_MASSES["DS"],
                        charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
            1: Particle("DS", bead_id=1,
                        position=rotated_array["S2"], mass=labeldata.BEAD_MASSES["DS"],
                        charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
            2: Particle("DF", bead_id=2,
                        position=rotated_array["F"], mass=labeldata.BEAD_MASSES["DF"],
                        charge=labeldata.BEAD_CHARGES["DF"],diameter=labeldata.BEAD_DIAMETERS["DF"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DF"],unit=unit.nanometer),
            3: Particle("DA", bead_id=3,
                        position=rotated_array["A"], mass=labeldata.BEAD_MASSES["DA"],
                        charge=labeldata.BEAD_CHARGES["DA"],diameter=labeldata.BEAD_DIAMETERS["DA"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DA"],unit=unit.nanometer),
            4: Particle("DM", bead_id=4,
                        position=rotated_array["M"], mass=labeldata.BEAD_MASSES["DM"],
                        charge=labeldata.BEAD_CHARGES["DM"],diameter=labeldata.BEAD_DIAMETERS["DM"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DM"],unit=unit.nanometer),
        }
        
        translated_array = {
            "S1": [6.429, 1.404, 3.83],
            "F": [3.011, 0.044, 2.740],
            "A": [-1.955, 1.173, 2.634],
            "M": [-6.145, -0.596, 3.521],
            "S2": [5.648, -2.815, 2.898],
            }
        
        self.translate_beads = {
            0: Particle("DS", bead_id=0,
                        position=translated_array["S1"], mass=labeldata.BEAD_MASSES["DS"],
                        charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
            1: Particle("DS", bead_id=1,
                        position=translated_array["S2"], mass=labeldata.BEAD_MASSES["DS"],
                        charge=labeldata.BEAD_CHARGES["DS"],diameter=labeldata.BEAD_DIAMETERS["DS"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DS"],unit=unit.nanometer),
            2: Particle("DF", bead_id=2,
                        position=translated_array["F"], mass=labeldata.BEAD_MASSES["DF"],
                        charge=labeldata.BEAD_CHARGES["DF"],diameter=labeldata.BEAD_DIAMETERS["DF"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DF"],unit=unit.nanometer),
            3: Particle("DA", bead_id=3,
                        position=translated_array["A"], mass=labeldata.BEAD_MASSES["DA"],
                        charge=labeldata.BEAD_CHARGES["DA"],diameter=labeldata.BEAD_DIAMETERS["DA"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DA"],unit=unit.nanometer),
            4: Particle("DM", bead_id=4,
                        position=translated_array["M"], mass=labeldata.BEAD_MASSES["DM"],
                        charge=labeldata.BEAD_CHARGES["DM"],diameter=labeldata.BEAD_DIAMETERS["DM"],
                        element=None,hydrophobicity=labeldata.PTM_BEAD_HYDROPHOBICITIES["DM"],unit=unit.nanometer),
            
        }
        
        self.label_domain = LabelDomain("ALEXA",
                                        beads=self.beads,
                                        bondmap=self.domainbondmap,
                                        potentials=self.potentials
                                        )
        self.rotated_label_domain = LabelDomain("ALEXA",
                                        beads=self.rotated_beads,
                                        bondmap=self.domainbondmap,
                                        potentials=self.potentials
                                        )
        self.translated_label_domain = LabelDomain("ALEXA",
                                        beads=self.translate_beads,
                                        bondmap=self.domainbondmap,
                                        potentials=self.potentials
                                        )

    def test_has_same_topology(self):
        """Test expected information is compared.

        Returns
        -------
        None.

        """
        self.assertTrue(self.label_domain.has_same_topology(self.label_domain))
        self.assertTrue(self.label_domain.has_same_topology(self.rotated_label_domain))
        self.assertTrue(self.label_domain.has_same_topology(self.translated_label_domain))

    def test_beads(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.beads, self.label_domain.beads)

    def test_bead_index_range(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {"start": 0, "end": 4}
        self.assertDictEqual(expected_dict, self.label_domain.bead_index_range)

    def test_particle_positions(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_positions = {
            0: [6.429, 1.404, 0.830],
            2: [3.011, 0.044, -0.260],
            3: [-1.955, 1.173, -0.366],
            4: [-6.145, -0.596, 0.521],
            1: [5.648, -2.815, -0.102],
        }
        actual_positions = self.label_domain.particle_positions
        for bead_id, bead_position in actual_positions.items():
            with self.subTest(bead_id=bead_id):
                np.testing.assert_allclose(bead_position, expected_positions[bead_id])

    def test_ordered_particle_positions(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_positions = np.array(
            [
                [6.429, 1.404, 0.830],
                [5.648, -2.815, -0.102],
                [3.011, 0.044, -0.260],
                [-1.955, 1.173, -0.366],
                [-6.145, -0.596, 0.521],
            ]
        )
        np.testing.assert_allclose(
            self.label_domain.ordered_particle_positions, expected_positions
        )

    def test_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = {0: 100.0, 1: 100.0, 2: 100.0, 3: 100.0, 4: 100.0}
        actual_masses = self.label_domain.particle_masses
        for bead_id, bead_mass in actual_masses.items():
            with self.subTest(bead_id=bead_id):
                self.assertAlmostEqual(expected_masses[bead_id], bead_mass)

    def test_ordered_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = np.array([100.0, 100.0, 100.0, 100.0, 100.0])
        np.testing.assert_allclose(
            self.label_domain.ordered_particle_masses, expected_masses
        )

    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.domainbondmap.bondmap.adj, self.label_domain.bondmap.bondmap.adj)

    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.label_domain.potentials.items():
            self.assertDictEqual(
                self.potentials[pot_type].serialize(), potential.serialize()
            )

    def test_bonding_pairs(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
            [0, 1], [0, 2], [1, 2], [2, 3], [3, 4],
        ]
        self.assertListEqual(expected_list, self.label_domain.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [ [0, 2, 3], [1, 2, 3], [2, 3, 4]]
        self.assertListEqual(expected_list, self.label_domain.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 2, 3, 4], [1, 2, 3, 4]]
        self.assertListEqual(expected_list, self.label_domain.dihedral_quartets)
    
    def test_centre_of_mass(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([1.3976, -0.158 ,  0.1246])
        actual_position = self.label_domain.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([1.3976, -0.158 ,  0.1246])
        actual_position = self.label_domain.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position)

    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {'max': 6.429, 'x': 6.429, 'y': 1.404, 'z': 0.83}
        self.assertDictEqual(expected_dict, self.label_domain.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {'min': -6.145, 'x': -6.145, 'y': -2.815, 'z': -0.366}
        self.assertDictEqual(expected_dict, self.label_domain.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([12.574,  4.219,  1.196])
        np.testing.assert_allclose(
            self.label_domain.molecule_dimensions, expected_dimensions
        )

    def test_molecule_length(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_length = 133.16750842454024
        actual_length = self.label_domain.molecule_length
        self.assertAlmostEqual(expected_length, actual_length)

    def test_translate(self):
        """Test expected information polymer was generated.

        Returns
        -------
        None.

        """
        
        translated_label_domain = self.label_domain.translate([0.0, 0.0, 3.0])
        LOGGER.debug(f"{translated_label_domain.particle_positions}")
        self.assertEqual(self.translated_label_domain, translated_label_domain)

    def test_translate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.label_domain.translate_self([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_label_domain, self.label_domain)

    def test_rotate(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        rotated_label_domain = self.label_domain.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_label_domain, rotated_label_domain)

    def test_rotate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.label_domain.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_label_domain, self.label_domain)

    def test_create_copy(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        label_domain_copy = self.label_domain.create_copy(
            bead_id_start=5,
            chain_id="B",
            potentials=copy.deepcopy(self.potentials),
        )

        expected_beads = """ATOM      6  DS  ALX B   6       6.429   1.404   0.830  1.00  0.00
ATOM      7  DS  ALX B   7       5.648  -2.815  -0.102  1.00  0.00
ATOM      8  DF  ALX B   8       3.011   0.044  -0.260  1.00  0.00
ATOM      9  DA  ALX B   9      -1.955   1.173  -0.366  1.00  0.00
ATOM     10  DM  ALX B  10      -6.145  -0.596   0.521  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, label_domain_copy.beads_to_pdb())

    def test_beads_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """ATOM      1  DS  ALX A   1       6.429   1.404   0.830  1.00  0.00
ATOM      2  DS  ALX A   2       5.648  -2.815  -0.102  1.00  0.00
ATOM      3  DF  ALX A   3       3.011   0.044  -0.260  1.00  0.00
ATOM      4  DA  ALX A   4      -1.955   1.173  -0.366  1.00  0.00
ATOM      5  DM  ALX A   5      -6.145  -0.596   0.521  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.label_domain.beads_to_pdb())

    def test_bonds_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """CONECT    1    2
CONECT    1    3
CONECT    2    3
CONECT    3    4
CONECT    4    5"""
        self.assertMultiLineEqual(expected_bonds, self.label_domain.bonds_to_pdb())

    def test_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_itp = """[ moleculetype ]
; Name      nrexcl
Nup49	    3

[ atoms ]
; nr type resnr residue atom cgnr
1 	 DS 	 1 	 ALX 	 DS 	 1
2 	 DS 	 2 	 ALX 	 DS 	 2
3 	 DF 	 3 	 ALX 	 DF 	 3
4 	 DA 	 4 	 ALX 	 DA 	 4
5 	 DM 	 5 	 ALX 	 DM 	 5

[ bonds ]
; i  j funct   c0       c1
1 	 2 	 1 	 0.440 	 10000.000
1 	 3 	 1 	 0.380 	 10000.000
2 	 3 	 1 	 0.380 	 10000.000
3 	 4 	 1 	 0.510 	 10000.000
4 	 5 	 1 	 0.460 	 10000.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 3 	 4 	 1 	 143.000 	 1000.000
2 	 3 	 4 	 1 	 143.000 	 1000.000
3 	 4 	 5 	 1 	 142.500 	 1000.000

"""
        self.assertMultiLineEqual(expected_itp, self.label_domain.to_itp("Nup49"))

    def test_monomers_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertIsNone(self.label_domain.monomers_to_itp())
    def test_beads_to_itp(self):
        """Test expected infomration was stored.

        Returns
        -------
        None.

        """
        expected_beads = """1 	 DS 	 1 	 ALX 	 DS 	 1
2 	 DS 	 2 	 ALX 	 DS 	 2
3 	 DF 	 3 	 ALX 	 DF 	 3
4 	 DA 	 4 	 ALX 	 DA 	 4
5 	 DM 	 5 	 ALX 	 DM 	 5"""
        self.assertMultiLineEqual(expected_beads, self.label_domain.beads_to_itp())
    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """1 	 2 	 1 	 0.440 	 10000.000
1 	 3 	 1 	 0.380 	 10000.000
2 	 3 	 1 	 0.380 	 10000.000
3 	 4 	 1 	 0.510 	 10000.000
4 	 5 	 1 	 0.460 	 10000.000"""
        self.assertMultiLineEqual(expected_bonds, self.label_domain.bonds_to_itp())

    def test_angles_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_angles = """1 	 3 	 4 	 1 	 143.000 	 1000.000
2 	 3 	 4 	 1 	 143.000 	 1000.000
3 	 4 	 5 	 1 	 142.500 	 1000.000"""
        self.assertMultiLineEqual(expected_angles, self.label_domain.angles_to_itp())

    def test_dihedrals_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        
        self.assertListEqual([], self.label_domain.dihedrals_to_itp())

    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {"CHAIN": ["1", "2", "3", "4", "5"]}
        actual_ndx_dict = self.label_domain.to_ndx()
        self.assertDictEqual(expected_ndx_dict, actual_ndx_dict)


    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_str = r"{'name': 'ALEXA', 'potentials': {'BONDING': {'constants': {}, 'parameters': ['r'], 'potential_type': ('BONDED', 'LabelBondedPotential'), 'functional_form': 'kb(r-b0)^2'}, 'ANGULAR': {'constants': {'k_theta': Quantity(value=1000, unit=kilojoule/(mole*radian**2))}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'LabelAnglePotential'), 'functional_form': 'Harmonic'}}, 'beads': {0: {'name': 'DS', 'position': array([6.429, 1.404, 0.83 ]), 'mass': 100, 'charge': -1.0, 'id': 0, 'diameter': 0.6}, 1: {'name': 'DS', 'position': array([ 5.648, -2.815, -0.102]), 'mass': 100, 'charge': -1.0, 'id': 1, 'diameter': 0.6}, 2: {'name': 'DF', 'position': array([ 3.011,  0.044, -0.26 ]), 'mass': 100, 'charge': 0.0, 'id': 2, 'diameter': 0.6}, 3: {'name': 'DA', 'position': array([-1.955,  1.173, -0.366]), 'mass': 100, 'charge': 0.0, 'id': 3, 'diameter': 0.6}, 4: {'name': 'DM', 'position': array([-6.145, -0.596,  0.521]), 'mass': 100, 'charge': 0.0, 'id': 4, 'diameter': 0.6}}, 'bonds': {0: [1, 2], 1: [0, 2], 2: [0, 1, 3], 3: [2, 4], 4: [3]}}"
        actual_dict = self.label_domain.serialize()
        self.assertMultiLineEqual(expected_str, str(actual_dict))
