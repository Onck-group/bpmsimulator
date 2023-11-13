# -*- coding: utf-8 -*-
"""
Script containing OnebpaProtein class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import copy
import numpy as np
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.domain.onebpacationpidomain import OnebpaCationPiDomain
from bpmsimulator.classes.bond.saccharidedomainbondmap import SaccharideDomainBondMap
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonomer
from bpmsimulator.classes.molecule.domain.onebpsdomain import OnebpsDomain
from bpmsimulator.classes.molecule.onebpamultidomaincationpiglycoprotein import OneBPAMultiDomainCationPiGlycoProtein, DEFAULT_POTENTIALS

import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OneBPAMultiDomainCationPiGlycoProteinTestCase(unittest.TestCase):
    """Test case for Onebpadomain class."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.protein_monomers = {
            0: OnebpaMonomer("PHE", [0.0, 0.0, 0.0], 0, 1),
            1: OnebpaMonomer("MET", [3.800, 0.0, 0.0], 1, 2),
            2: OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 2, 3),
            3: OnebpaMonomer("LEU", [3.800, 6.582, 0.0], 3, 4),
            4: OnebpaMonomer("LYS", [0.0, 6.582, 0.0], 4, 5),
        }
        self.protein_translated_monomers = {
            0: OnebpaMonomer("PHE", [0.0, 0.0, 3.0], 0, 1),
            1: OnebpaMonomer("MET", [3.800, 0.0, 3.0], 1, 2),
            2: OnebpaMonomer("GLY", [5.700, 3.291, 3.0], 2, 3),
            3: OnebpaMonomer("LEU", [3.800, 6.582, 3.0], 3, 4),
            4: OnebpaMonomer("LYS", [0.0, 6.582, 3.0], 4, 5),
        }
        self.protein_rotated_monomers = {
            0: OnebpaMonomer("PHE", [0.0, 0.0, 0.0], 0, 1),
            1: OnebpaMonomer("MET", [-3.800, 0.0, 0.0], 1, 2),
            2: OnebpaMonomer("GLY", [-5.700, -3.291, 0.0], 2, 3),
            3: OnebpaMonomer("LEU", [-3.800, -6.582, 0.0], 3, 4),
            4: OnebpaMonomer("LYS", [0.0, -6.582, 0.0], 4, 5),
        }

        self.sacc_monomers = {
            5: OnebpsMonomer.from_position_array("G", [[0.0, 0.0, 0.0],
                                                       [0.0, 0.0, 1.0]], 5, "A", bead_start_index=5),
            6: OnebpsMonomer.from_position_array("N", [[3.800, 0.0, 0.0],
                                                       [3.800, 0.0, 1.0]], 6, "A", bead_start_index=7),
            7: OnebpsMonomer.from_position_array("G", [[5.700, 3.291, 0.0],
                                                       [5.700, 3.291, 1.0]], 7, "A",bead_start_index=9),
            8: OnebpsMonomer.from_position_array("N", [[3.800, 6.582, 0.0],
                                                       [3.800, 6.582, 1.0]], 8, "A",bead_start_index=11),
            9: OnebpsMonomer.from_position_array("G", [[0.0, 6.582, 0.0]], 9, "A",bead_start_index=13),
        }
        self.sacc_translated_monomers = {
            5: OnebpsMonomer.from_position_array("G", [[0.0, 0.0, 3.0],
                                                       [0.0, 0.0, 4.0]], 5, "A", bead_start_index=5),
            6: OnebpsMonomer.from_position_array("N", [[3.800, 0.0, 3.0],
                                                       [3.800, 0.0, 4.0]], 6, "A", bead_start_index=7),
            7: OnebpsMonomer.from_position_array("G", [[5.700, 3.291, 3.0],
                                                       [5.700, 3.291, 4.0]], 7, "A",bead_start_index=9),
            8: OnebpsMonomer.from_position_array("N", [[3.800, 6.582, 3.0],
                                                       [3.800, 6.582, 4.0]], 8, "A",bead_start_index=11),
            9: OnebpsMonomer.from_position_array("G", [[0.0, 6.582, 3.0]], 9, "A",bead_start_index=13),
        }
        self.sacc_rotated_monomers = {
            5: OnebpsMonomer.from_position_array("G", [[0.0, 0.0, 0.0],
                                                       [0.0, 0.0, 1.0]], 5, "A", bead_start_index=5),
            6: OnebpsMonomer.from_position_array("N", [[-3.800, 0.0, 0.0],
                                                       [-3.800, 0.0, 1.0]], 6, "A", bead_start_index=7),
            7: OnebpsMonomer.from_position_array("G", [[-5.700, -3.291, 0.0],
                                                       [-5.700, -3.291, 1.0]], 7, "A", bead_start_index=9),
            8: OnebpsMonomer.from_position_array("N", [[-3.800, -6.582, 0.0],
                                                       [-3.800, -6.582, 1.0]], 8, "A", bead_start_index=11),
            9: OnebpsMonomer.from_position_array("G", [[0.0, -6.582, 0.0]], 9, "A", bead_start_index=13),
        }
        self.beads = {
            self.protein_monomers[i].beads[0].id: self.protein_monomers[i].beads[0]
            for i in self.protein_monomers.keys()
        }
        for monomer in self.sacc_monomers.values():
            self.beads.update({bead.id: bead for bead in monomer.beads})
        self.protein_domainbondmap = DomainBondMap({0: {1: {}}, 1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {}})
        self.sacc_domainbondmap = SaccharideDomainBondMap({5: {7: {}}, 7: {9: {}}, 9: {11: {}}, 11: {13: {}}, 13: {}})
        self.bondmap = BondMap(domainmaps={"Nup49":self.protein_domainbondmap,
                                           "HA":self.sacc_domainbondmap}, domain_connections={("Nup49","HA"):[4,5]})
        self.potentials = DEFAULT_POTENTIALS
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 0, 1]), 180
        )
        self.protein_domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.protein_monomers,
            bondmap=self.protein_domainbondmap,
            potentials=copy.deepcopy(self.potentials),
            update_potential_values=False,
        )
        self.protein_translated_domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.protein_translated_monomers,
            bondmap=self.protein_domainbondmap,
            potentials=copy.deepcopy(self.potentials),
            update_potential_values=False,
        )
        self.protein_rotated_domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.protein_rotated_monomers,
            bondmap=self.protein_domainbondmap,
            potentials=copy.deepcopy(self.potentials),
            update_potential_values=False,
        )
        self.saccharide = OnebpsDomain(
            "HA",
            monomers=self.sacc_monomers,
            bondmap=self.sacc_domainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.translated_saccharide = OnebpsDomain(
            "HA",
            monomers=self.sacc_translated_monomers,
            bondmap=self.sacc_domainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.rotated_saccharide = OnebpsDomain(
            "HA",
            monomers=self.sacc_rotated_monomers,
            bondmap=self.sacc_domainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.glycoprotein = OneBPAMultiDomainCationPiGlycoProtein(
            "Nup49",
            domains={self.protein_domain.name: self.protein_domain,
                     self.saccharide.name: self.saccharide},
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            )
        self.translated_glycoprotein = OneBPAMultiDomainCationPiGlycoProtein(
            "Nup49",
            domains={self.protein_translated_domain.name: self.protein_translated_domain,
                     self.translated_saccharide.name: self.translated_saccharide},
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            )
        self.rotated_glycoprotein = OneBPAMultiDomainCationPiGlycoProtein(
            "Nup49",
            domains={self.protein_rotated_domain.name: self.protein_rotated_domain,
                     self.rotated_saccharide.name: self.rotated_saccharide
                     },
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.potentials
        del self.glycoprotein
        del self.translated_glycoprotein
        del self.rotated_glycoprotein

    def test_has_same_topology(self):
        """Test expected information is compared.

        Returns
        -------
        None.

        """
        self.assertTrue(self.glycoprotein.has_same_topology(self.glycoprotein))
        self.assertTrue(self.glycoprotein.has_same_topology(self.rotated_glycoprotein))
        self.assertTrue(self.glycoprotein.has_same_topology(self.translated_glycoprotein))

    def test_monomers(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual({**self.protein_monomers,
                              **self.sacc_monomers},
                              self.glycoprotein.monomers)

    def test_beads(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.beads, self.glycoprotein.beads)

    def test_bead_index_range(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {"start": 0, "end": 13}
        self.assertDictEqual(expected_dict, self.glycoprotein.bead_index_range)

    def test_residues(self):
        """Test expected infomration is stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual({**self.protein_monomers,
                              **self.sacc_monomers},
                             self.glycoprotein.residues())

    def test_particle_positions(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_positions = {
            0: [0.0, 0.0, 0.0],
            1: [3.800, 0.0, 0.0],
            2: [5.700, 3.291, 0.0],
            3: [3.800, 6.582, 0.0],
            4: [0.0, 6.582, 0.0],
            5: [0.0, 0.0, 0.0],
            6: [0.0, 0.0, 1.0],
            7: [3.800, 0.0, 0.0],
            8: [3.800, 0.0, 1.0],
            9: [5.700, 3.291, 0.0],
            10: [5.700, 3.291, 1.0],
            11: [3.800, 6.582, 0.0],
            12: [3.800, 6.582, 1.0],
            13: [0.0, 6.582, 0.0],
        }
        actual_positions = self.glycoprotein.particle_positions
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
                [0.0, 0.0, 0.0],
                [3.800, 0.0, 0.0],
                [5.700, 3.291, 0.0],
                [3.800, 6.582, 0.0],
                [0.0, 6.582, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0],
                [3.800, 0.0, 0.0],
                [3.800, 0.0, 1.0],
                [5.700, 3.291, 0.0],
                [5.700, 3.291, 1.0],
                [3.800, 6.582, 0.0],
                [3.800, 6.582, 1.0],
                [0.0, 6.582, 0.0],
            ]
        )
        np.testing.assert_allclose(
            self.glycoprotein.ordered_particle_positions, expected_positions
        )

    def test_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = {0: 124.0, 1: 124.0, 2: 124.0, 3: 124.0, 4: 124.0,
                           5: 175.116, 6:0.0,
                           7: 203.194, 8:0.0,
                           9: 175.116, 10:0.0,
                           11: 203.194, 12:0.0,
                           13: 175.116}
        actual_masses = self.glycoprotein.particle_masses
        for bead_id, bead_mass in actual_masses.items():
            with self.subTest(bead_id=bead_id):
                self.assertAlmostEqual(expected_masses[bead_id], bead_mass)

    def test_ordered_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = np.array([124.0, 124.0, 124.0, 124.0, 124.0,175.116, 0.0, 203.194, 0.0, 175.116, 0.0, 203.194, 0.0, 175.116])
        np.testing.assert_allclose(
            self.glycoprotein.ordered_particle_masses, expected_masses
        )

    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.bondmap.bondmap.adj, self.glycoprotein.bondmap.bondmap.adj)

    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.glycoprotein.potentials.items():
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
            [0, 1],
            [1, 2],
            [2, 3],
            [3, 4],
            [4, 5], [5, 7], [7, 9], [9, 11], [11, 13]
                        
        ]
        self.assertListEqual(expected_list, self.glycoprotein.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1, 2], [1, 2, 3], [2, 3, 4],
                         [3, 4, 5],
                         [4, 5, 7],
                         [5, 7, 9],
                         [7, 9, 11],
                         [9, 11, 13]]
        self.assertListEqual(expected_list, self.glycoprotein.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1, 2, 3],
                         [1, 2, 3, 4],
                         [2, 3, 4, 5],
                         [3, 4, 5, 7],
                         [4, 5, 7, 9],
                         [5, 7, 9, 11],
                         [7, 9, 11, 13]]
        self.assertListEqual(expected_list, self.glycoprotein.dihedral_quartets)

    def test_disulphide_links(self):
        """Test expected error is raised.

        Returns
        -------
        None.

        """
        with self.assertRaises(ValueError) as valerr:
            self.glycoprotein.disulphide_links()
        self.assertEqual(("Not implemented in 1BPA model",), valerr.exception.args)

    def test_centre_of_mass(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.701256, 3.291   , 0.    ])
        actual_position = self.glycoprotein.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position,atol=1e-5)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.85    , 3.055929, 0.285714])
        actual_position = self.glycoprotein.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position,atol=1e-5)
    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 5.7, "y": 6.582, "z": 1.0, "max": 6.582}
        self.assertDictEqual(expected_dict, self.glycoprotein.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 0.0, "y": 0.0, "z": 0.0, "min": 0.0}
        self.assertDictEqual(expected_dict, self.glycoprotein.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([5.7, 6.582, 1.0])
        np.testing.assert_allclose(
            self.glycoprotein.molecule_dimensions, expected_dimensions
        )

    def test_molecule_length(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_length = 38.0
        actual_length = self.glycoprotein.molecule_length
        self.assertAlmostEqual(expected_length, actual_length)

    def test_translate(self):
        """Test expected information polymer was generated.

        Returns
        -------
        None.

        """
        translated_glycoprotein = self.glycoprotein.translate([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_glycoprotein, translated_glycoprotein)

    def test_translate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.glycoprotein.translate_self([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_glycoprotein, self.glycoprotein)

    def test_rotate(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        rotated_glycoprotein = self.glycoprotein.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_glycoprotein, rotated_glycoprotein)

    def test_rotate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.glycoprotein.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_glycoprotein, self.glycoprotein)

    def test_create_copy(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        glycoprotein_copy = self.glycoprotein.create_copy(
            bead_id_start=5,
            monomer_id_start=5,
            chain_id="A",
            potentials=copy.deepcopy(self.potentials),
        )

        expected_pdb = """ATOM      6  F   PHE A   1       0.000   0.000   0.000  1.00  0.00
ATOM      7  M   MET A   2       3.800   0.000   0.000  1.00  0.00
ATOM      8  G   GLY A   3       5.700   3.291   0.000  1.00  0.00
ATOM      9  L   LEU A   4       3.800   6.582   0.000  1.00  0.00
ATOM     10  K   LYS A   5       0.000   6.582   0.000  1.00  0.00
ATOM     11  SG  GCU A  11       0.000   0.000   0.000  1.00  0.00
ATOM     12 SVG  GCU A  11       0.000   0.000   1.000  1.00  0.00
ATOM     13  SN  NAG A  12       3.800   0.000   0.000  1.00  0.00
ATOM     14 SVN  NAG A  12       3.800   0.000   1.000  1.00  0.00
ATOM     15  SG  GCU A  13       5.700   3.291   0.000  1.00  0.00
ATOM     16 SVG  GCU A  13       5.700   3.291   1.000  1.00  0.00
ATOM     17  SN  NAG A  14       3.800   6.582   0.000  1.00  0.00
ATOM     18 SVN  NAG A  14       3.800   6.582   1.000  1.00  0.00
ATOM     19  SG  GCU A  15       0.000   6.582   0.000  1.00  0.00
CONECT    6    7
CONECT    7    8
CONECT    8    9
CONECT    9   10
CONECT   10   11
CONECT   11   13
CONECT   13   15
CONECT   15   17
CONECT   17   19
TER
"""
        self.assertEqual(expected_pdb, glycoprotein_copy.to_pdb())

    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """ATOM      1  F   PHE A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2  M   MET A   2       3.800   0.000   0.000  1.00  0.00
ATOM      3  G   GLY A   3       5.700   3.291   0.000  1.00  0.00
ATOM      4  L   LEU A   4       3.800   6.582   0.000  1.00  0.00
ATOM      5  K   LYS A   5       0.000   6.582   0.000  1.00  0.00
ATOM      6  SG  GCU A   6       0.000   0.000   0.000  1.00  0.00
ATOM      7 SVG  GCU A   6       0.000   0.000   1.000  1.00  0.00
ATOM      8  SN  NAG A   7       3.800   0.000   0.000  1.00  0.00
ATOM      9 SVN  NAG A   7       3.800   0.000   1.000  1.00  0.00
ATOM     10  SG  GCU A   8       5.700   3.291   0.000  1.00  0.00
ATOM     11 SVG  GCU A   8       5.700   3.291   1.000  1.00  0.00
ATOM     12  SN  NAG A   9       3.800   6.582   0.000  1.00  0.00
ATOM     13 SVN  NAG A   9       3.800   6.582   1.000  1.00  0.00
ATOM     14  SG  GCU A  10       0.000   6.582   0.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5
CONECT    5    6
CONECT    6    8
CONECT    8   10
CONECT   10   12
CONECT   12   14
TER
"""
        self.assertEqual(expected_pdb, self.glycoprotein.to_pdb())

    def test_beads_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """ATOM      1  F   PHE A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2  M   MET A   2       3.800   0.000   0.000  1.00  0.00
ATOM      3  G   GLY A   3       5.700   3.291   0.000  1.00  0.00
ATOM      4  L   LEU A   4       3.800   6.582   0.000  1.00  0.00
ATOM      5  K   LYS A   5       0.000   6.582   0.000  1.00  0.00
ATOM      6  SG  GCU A   6       0.000   0.000   0.000  1.00  0.00
ATOM      7 SVG  GCU A   6       0.000   0.000   1.000  1.00  0.00
ATOM      8  SN  NAG A   7       3.800   0.000   0.000  1.00  0.00
ATOM      9 SVN  NAG A   7       3.800   0.000   1.000  1.00  0.00
ATOM     10  SG  GCU A   8       5.700   3.291   0.000  1.00  0.00
ATOM     11 SVG  GCU A   8       5.700   3.291   1.000  1.00  0.00
ATOM     12  SN  NAG A   9       3.800   6.582   0.000  1.00  0.00
ATOM     13 SVN  NAG A   9       3.800   6.582   1.000  1.00  0.00
ATOM     14  SG  GCU A  10       0.000   6.582   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.glycoprotein.beads_to_pdb())

    def test_bonds_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5
CONECT    5    6
CONECT    6    8
CONECT    8   10
CONECT   10   12
CONECT   12   14"""
        self.assertMultiLineEqual(expected_bonds, self.glycoprotein.bonds_to_pdb())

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
1 	 F 	 1 	 PHE 	 F 	 1
2 	 M 	 2 	 MET 	 M 	 2
3 	 G 	 3 	 GLY 	 G 	 3
4 	 L 	 4 	 LEU 	 L 	 4
5 	 K 	 5 	 LYS 	 K 	 5
6 	 SG 	 6 	 GCU 	 SG 	 6
7 	 SVG 	 6 	 GCU 	 SVG 	 7
8 	 SN 	 7 	 NAG 	 SN 	 8
9 	 SVN 	 7 	 NAG 	 SVN 	 9
10 	 SG 	 8 	 GCU 	 SG 	 10
11 	 SVG 	 8 	 GCU 	 SVG 	 11
12 	 SN 	 9 	 NAG 	 SN 	 12
13 	 SVN 	 9 	 NAG 	 SVN 	 13
14 	 SG 	 10 	 GCU 	 SG 	 14

[ bonds ]
; i  j funct  c0  c1
1 	 2 	 1 	 0.380 	 8038.000
2 	 3 	 1 	 0.380 	 8038.000
3 	 4 	 1 	 0.380 	 8038.000
4 	 5 	 1 	 0.380 	 8038.000
6 	 8 	 1 	 0.560 	 8038.000
8 	 10 	 1 	 0.490 	 8038.000
10 	 12 	 1 	 0.560 	 8038.000
12 	 14 	 1 	 0.490 	 8038.000
5 	 6 	 1 	 0.240 	 8038.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 8 	 3 	 1
2 	 3 	 4 	 8 	 1 	 1
3 	 4 	 5 	 8 	 3 	 1
6 	 8 	 10 	 8 	 42 	 1
8 	 10 	 12 	 8 	 41 	 1
10 	 12 	 14 	 8 	 42 	 1
8 	 10 	 14 	 8 	 47 	 1

[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
1 	 2 	 3 	 4 	 8 	 31 	 1
2 	 3 	 4 	 5 	 8 	 13 	 1
6 	 8 	 10 	 12 	 8 	 42 	 1
8 	 10 	 12 	 14 	 8 	 41 	 1
6 	 8 	 10 	 14 	 8 	 47 	 1

[ virtual_sites2 ]
; ai 	 aj 	 ak 	 func 	 a
7 	 6 	 8 	 1 	 0.5
9 	 8 	 10 	 1 	 0.5
11 	 10 	 12 	 1 	 0.5
13 	 12 	 14 	 1 	 0.5

"""
        self.assertMultiLineEqual(expected_itp, self.glycoprotein.to_itp("Nup49"))

    def test_monomers_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_monomers = """1 	 F 	 1 	 PHE 	 F 	 1
2 	 M 	 2 	 MET 	 M 	 2
3 	 G 	 3 	 GLY 	 G 	 3
4 	 L 	 4 	 LEU 	 L 	 4
5 	 K 	 5 	 LYS 	 K 	 5
6 	 SG 	 6 	 GCU 	 SG 	 6
7 	 SVG 	 6 	 GCU 	 SVG 	 7
8 	 SN 	 7 	 NAG 	 SN 	 8
9 	 SVN 	 7 	 NAG 	 SVN 	 9
10 	 SG 	 8 	 GCU 	 SG 	 10
11 	 SVG 	 8 	 GCU 	 SVG 	 11
12 	 SN 	 9 	 NAG 	 SN 	 12
13 	 SVN 	 9 	 NAG 	 SVN 	 13
14 	 SG 	 10 	 GCU 	 SG 	 14"""
        self.assertMultiLineEqual(expected_monomers, self.glycoprotein.monomers_to_itp())

    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """1 	 2 	 1 	 0.380 	 8038.000
2 	 3 	 1 	 0.380 	 8038.000
3 	 4 	 1 	 0.380 	 8038.000
4 	 5 	 1 	 0.380 	 8038.000
6 	 8 	 1 	 0.560 	 8038.000
8 	 10 	 1 	 0.490 	 8038.000
10 	 12 	 1 	 0.560 	 8038.000
12 	 14 	 1 	 0.490 	 8038.000
5 	 6 	 1 	 0.240 	 8038.000"""
        self.assertMultiLineEqual(expected_bonds, self.glycoprotein.bonds_to_itp())

    def test_angles_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_angles = """[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 8 	 3 	 1
2 	 3 	 4 	 8 	 1 	 1
3 	 4 	 5 	 8 	 3 	 1
6 	 8 	 10 	 8 	 42 	 1
8 	 10 	 12 	 8 	 41 	 1
10 	 12 	 14 	 8 	 42 	 1
8 	 10 	 14 	 8 	 47 	 1"""
        self.assertMultiLineEqual(expected_angles, self.glycoprotein.angles_to_itp())

    def test_dihedrals_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_dihedrals = """[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
1 	 2 	 3 	 4 	 8 	 31 	 1
2 	 3 	 4 	 5 	 8 	 13 	 1
6 	 8 	 10 	 12 	 8 	 42 	 1
8 	 10 	 12 	 14 	 8 	 41 	 1
6 	 8 	 10 	 14 	 8 	 47 	 1"""
        self.assertMultiLineEqual(expected_dihedrals, self.glycoprotein.dihedrals_to_itp())

    def test_vsites_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_vsites = """[ virtual_sites2 ]
; ai 	 aj 	 ak 	 func 	 a
7 	 6 	 8 	 1 	 0.5
9 	 8 	 10 	 1 	 0.5
11 	 10 	 12 	 1 	 0.5
13 	 12 	 14 	 1 	 0.5"""
        self.assertMultiLineEqual(expected_vsites, self.glycoprotein.vsites_to_itp())

    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {
            'MOLECULE': ['1',
              '2',
              '3',
              '4',
              '5',
              '6',
              '7',
              '8',
              '9',
              '10',
              '11',
              '12',
              '13',
              '14'],
            'POLYSACCH_BEAD': ['6', '8', '10', '12', '14'],
            'POLYSACCH_VSITE': ['7', '9', '11', '13'],
            "CHAIN": ["2", "3", "4"],
            "RK": ["5"],
            "FYW": ["1"],
        }
        actual_ndx_dict = self.glycoprotein.to_ndx()
        self.assertDictEqual(expected_ndx_dict, actual_ndx_dict)

    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_str = r"{'name': 'Nup49', 'potentials': {'1BPABONDING': {'constants': {'kb': Quantity(value=8038, unit=kilojoule/(nanometer**2*mole)), 'b0': Quantity(value=0.38, unit=nanometer)}, 'parameters': ['r'], 'potential_type': ('BONDED', 'UniformHarmonicBondPotential'), 'functional_form': 'kb(r-b0)^2'}, '1BPAANGULAR': {'constants': {}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'OnebpaAnglePotential'), 'functional_form': 'tabulated'}, '1BPADIHEDRAL': {'constants': {}, 'parameters': ['phi'], 'potential_type': ('DIHEDRAL', 'OnebpaDihedralPotential'), 'functional_form': 'tabulated'}, '1BPSBONDING': {'constants': {}, 'parameters': ['r'], 'potential_type': ('BONDED', 'OneBPSBondedPotential'), 'functional_form': 'kb(r-b0)^2'}, '1BPSANGULAR': {'constants': {}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'OneBPSAnglePotential'), 'functional_form': 'tabular'}, '1BPSDIHEDRAL': {'constants': {}, 'parameters': ['phi'], 'potential_type': ('DIHEDRAL', 'OnebpsDihedralPotential'), 'functional_form': 'tabular'}, 'NONBONDED': {'constants': {}, 'parameters': ['r'], 'potential_type': ('NONBONDED', 'Nonbonded1BPA3BPNPotential'), 'functional_form': ''}}, 'monomers': {0: {'beads': {0: {'name': 'PHE', 'position': array([0., 0., 0.]), 'mass': 124, 'charge': 0, 'id': 0, 'diameter': 0.6}}, 'monomer ID': 0, 'residue': 'PHE', 'chain_position': 1, 'internal_bonds': None}, 1: {'beads': {1: {'name': 'MET', 'position': array([3.8, 0. , 0. ]), 'mass': 124, 'charge': 0, 'id': 1, 'diameter': 0.6}}, 'monomer ID': 1, 'residue': 'MET', 'chain_position': 2, 'internal_bonds': None}, 2: {'beads': {2: {'name': 'GLY', 'position': array([5.7  , 3.291, 0.   ]), 'mass': 124, 'charge': 0, 'id': 2, 'diameter': 0.6}}, 'monomer ID': 2, 'residue': 'GLY', 'chain_position': 3, 'internal_bonds': None}, 3: {'beads': {3: {'name': 'LEU', 'position': array([3.8  , 6.582, 0.   ]), 'mass': 124, 'charge': 0, 'id': 3, 'diameter': 0.6}}, 'monomer ID': 3, 'residue': 'LEU', 'chain_position': 4, 'internal_bonds': None}, 4: {'beads': {4: {'name': 'LYS', 'position': array([0.   , 6.582, 0.   ]), 'mass': 124, 'charge': 1, 'id': 4, 'diameter': 0.6}}, 'monomer ID': 4, 'residue': 'LYS', 'chain_position': 5, 'internal_bonds': None}, 5: {'beads': {5: {'name': 'SG', 'position': array([0., 0., 0.]), 'mass': 175.116, 'charge': 0, 'id': 5, 'diameter': 0}, 6: {'name': 'SVG', 'position': array([0., 0., 1.]), 'mass': 0, 'charge': -1, 'id': 6, 'diameter': 0.384}}, 'monomer ID': 5, 'name': 'GCU', 'internal_bonds': None}, 6: {'beads': {7: {'name': 'SN', 'position': array([3.8, 0. , 0. ]), 'mass': 203.194, 'charge': 0, 'id': 7, 'diameter': 0}, 8: {'name': 'SVN', 'position': array([3.8, 0. , 1. ]), 'mass': 0, 'charge': -1, 'id': 8, 'diameter': 0.384}}, 'monomer ID': 6, 'name': 'NAG', 'internal_bonds': None}, 7: {'beads': {9: {'name': 'SG', 'position': array([5.7  , 3.291, 0.   ]), 'mass': 175.116, 'charge': 0, 'id': 9, 'diameter': 0}, 10: {'name': 'SVG', 'position': array([5.7  , 3.291, 1.   ]), 'mass': 0, 'charge': -1, 'id': 10, 'diameter': 0.384}}, 'monomer ID': 7, 'name': 'GCU', 'internal_bonds': None}, 8: {'beads': {11: {'name': 'SN', 'position': array([3.8  , 6.582, 0.   ]), 'mass': 203.194, 'charge': 0, 'id': 11, 'diameter': 0}, 12: {'name': 'SVN', 'position': array([3.8  , 6.582, 1.   ]), 'mass': 0, 'charge': -1, 'id': 12, 'diameter': 0.384}}, 'monomer ID': 8, 'name': 'NAG', 'internal_bonds': None}, 9: {'beads': {13: {'name': 'SG', 'position': array([0.   , 6.582, 0.   ]), 'mass': 175.116, 'charge': 0, 'id': 13, 'diameter': 0}}, 'monomer ID': 9, 'name': 'GCU', 'internal_bonds': None}}, 'bonds': {0: [1], 1: [0, 2], 2: [1, 3], 3: [2, 4], 4: [3, 5], 5: [7, 4], 7: [5, 9], 9: [7, 11], 11: [9, 13], 13: [11]}}"
        actual_dict = self.glycoprotein.serialize()
        self.assertMultiLineEqual(expected_str, str(actual_dict))
