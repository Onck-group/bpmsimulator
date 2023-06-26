# -*- coding: utf-8 -*-
"""
Script containing LabelledOnebpaCationPiProtein class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import copy
import numpy as np
from openmm import unit
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.molecule.domain.onebpacationpidomain import OnebpaCationPiDomain
from bpmsimulator.classes.molecule.domain.labeldomain import LabelDomain
from bpmsimulator.classes.molecule.labelledonebpamultidomaincationpiprotein import LabelledOneBPAMultiDomainCationPiProtein, DEFAULT_POTENTIALS
from bpmsimulator.information import onebpadata, labeldata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class LabelledOnebpaCationPiMultiDomainTestCase(unittest.TestCase):
    """Test case for Onebpadomain class."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.potentials = DEFAULT_POTENTIALS
        self.label_setup()
        self.monomers = {
            5: OnebpaMonomer("PHE", [0.0, 0.0, 0.0], 5, 6),
            6: OnebpaMonomer("MET", [3.800, 0.0, 0.0], 6, 7),
            7: OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 7, 8),
            8: OnebpaMonomer("LEU", [3.800, 6.582, 0.0], 8, 9),
            9: OnebpaMonomer("LYS", [0.0, 6.582, 0.0], 9, 10),
        }
        self.translated_monomers = {
            5: OnebpaMonomer("PHE", [0.0, 0.0, 3.0], 5, 6),
            6: OnebpaMonomer("MET", [3.800, 0.0, 3.0], 6, 7),
            7: OnebpaMonomer("GLY", [5.700, 3.291, 3.0], 7, 8),
            8: OnebpaMonomer("LEU", [3.800, 6.582, 3.0], 8, 9),
            9: OnebpaMonomer("LYS", [0.0, 6.582, 3.0], 9, 10),
        }
        self.rotated_monomers = {
            5: OnebpaMonomer("PHE", [0.0, 0.0, 0.0], 5, 6),
            6: OnebpaMonomer("MET", [-3.800, 0.0, 0.0], 6, 7),
            7: OnebpaMonomer("GLY", [-5.700, -3.291, 0.0], 7, 8),
            8: OnebpaMonomer("LEU", [-3.800, -6.582, 0.0], 8, 9),
            9: OnebpaMonomer("LYS", [0.0, -6.582, 0.0], 9, 10),
        }
        
        self.proteindomainbondmap = DomainBondMap({5: {6: {}}, 6: {7: {}}, 7: {8: {}}, 8: {9: {}}, 9: {}})
        self.bondmap = BondMap(domainmaps={"Nup49":self.proteindomainbondmap,
                                           "ALEXA":self.labeldomainbondmap},
                               domain_connections={("Nup49","ALEXA"):[4,5]})
        
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 0, 1]), 180
        )
        self.domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.monomers,
            bondmap=self.proteindomainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.beads = {**self.label_domain.beads, **self.domain.beads}
        self.translated_domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.translated_monomers,
            bondmap=self.proteindomainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.rotated_domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.rotated_monomers,
            bondmap=self.proteindomainbondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.protein = LabelledOneBPAMultiDomainCationPiProtein(
            "Nup49",
            domains={self.domain.name: self.domain,
                     self.label_domain.name: self.label_domain},
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            )
        self.translated_protein = LabelledOneBPAMultiDomainCationPiProtein(
            "Nup49",
            domains={self.translated_domain.name: self.translated_domain,
                     self.translated_label_domain.name: self.translated_label_domain},
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            )
        self.rotated_protein = LabelledOneBPAMultiDomainCationPiProtein(
            "Nup49",
            domains={self.rotated_domain.name: self.rotated_domain,
                     self.rotated_label_domain.name: self.rotated_label_domain},
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            )
    
    def label_setup(self):
        """Set up for label domains.

        Returns
        -------
        None.

        """
        
        position_array_ALEXA = {
            "S1": [6.429, 1.404, 0.830],
            "F": [3.011, 0.044, -0.260],
            "A": [-1.955, 1.173, -0.366],
            "M": [-6.145, -0.596, 0.521],
            "S2": [5.648, -2.815, -0.102],
            }
        
        beads = {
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
        self.labeldomainbondmap = DomainBondMap(adjecency_rep={0:{1:{}, 2:{}},
                                                          1:{ 2:{},},
                                                          2:{3:{}},
                                                     3:{4:{}}})
        
        rotated_array =  {
        "S1": [-6.429, -1.404, 0.830],
        "F": [-3.011, -0.044, -0.260],
        "A": [1.955, -1.173, -0.366],
        "M": [6.145, 0.596, 0.521],
        "S2": [-5.648, 2.815, -0.102],
        }
        
        rotated_beads = {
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
        
        translate_beads = {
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
                                        beads=beads,
                                        bondmap=self.labeldomainbondmap,
                                        potentials=self.potentials
                                        )
        self.rotated_label_domain = LabelDomain("ALEXA",
                                        beads=rotated_beads,
                                        bondmap=self.labeldomainbondmap,
                                        potentials=self.potentials
                                        )
        self.translated_label_domain = LabelDomain("ALEXA",
                                        beads=translate_beads,
                                        bondmap=self.labeldomainbondmap,
                                        potentials=self.potentials
                                        )
    
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.potentials
        del self.protein
        del self.translated_protein
        del self.rotated_protein

    def test_has_same_topology(self):
        """Test expected information is compared.

        Returns
        -------
        None.

        """
        self.assertTrue(self.protein.has_same_topology(self.protein))
        self.assertTrue(self.protein.has_same_topology(self.rotated_protein))
        self.assertTrue(self.protein.has_same_topology(self.translated_protein))

    def test_monomers(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.protein.monomers)

    def test_beads(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.beads, self.protein.beads)

    def test_bead_index_range(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {"start": 0, "end": 9}
        self.assertDictEqual(expected_dict, self.protein.bead_index_range)

    def test_residues(self):
        """Test expected infomration is stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.protein.residues())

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
            5: [0.0, 0.0, 0.0],
            6: [3.800, 0.0, 0.0],
            7: [5.700, 3.291, 0.0],
            8: [3.800, 6.582, 0.0],
            9: [0.0, 6.582, 0.0],
        }
        actual_positions = self.protein.particle_positions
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
                [0.0, 0.0, 0.0],
                [3.800, 0.0, 0.0],
                [5.700, 3.291, 0.0],
                [3.800, 6.582, 0.0],
                [0.0, 6.582, 0.0],
            ]
        )
        np.testing.assert_allclose(
            self.protein.ordered_particle_positions, expected_positions
        )

    def test_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = {0: 100.0, 1: 100.0, 2: 100.0, 3: 100.0, 4: 100.0, 5: 124.0, 6: 124.0, 7: 124.0, 8: 124.0, 9: 124.0}
        actual_masses = self.protein.particle_masses
        for bead_id, bead_mass in actual_masses.items():
            with self.subTest(bead_id=bead_id):
                self.assertAlmostEqual(expected_masses[bead_id], bead_mass)

    def test_ordered_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = np.array([100.0, 100.0, 100.0, 100.0, 100.0, 124.0, 124.0, 124.0, 124.0, 124.0])
        np.testing.assert_allclose(
            self.protein.ordered_particle_masses, expected_masses
        )

    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.bondmap.bondmap.adj, self.protein.bondmap.bondmap.adj)

    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.protein.potentials.items():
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
            [0, 1], [0, 2], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [8, 9]
        ]
        self.assertListEqual(expected_list, self.protein.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
  [0, 2, 3],
  [1, 2, 3],
  [2, 3, 4],
  [3, 4, 5],
  [4, 5, 6],
  [5, 6, 7],
  [6, 7, 8],
  [7, 8, 9]]
        self.assertListEqual(expected_list, self.protein.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 2, 3, 4],
  [1, 2, 3, 4],
  [2, 3, 4, 5],
  [3, 4, 5, 6],
  [4, 5, 6, 7],
  [5, 6, 7, 8],
  [6, 7, 8, 9]]
        self.assertListEqual(expected_list, self.protein.dihedral_quartets)

    def test_disulphide_links(self):
        """Test expected error is raised.

        Returns
        -------
        None.

        """
        with self.assertRaises(ValueError) as valerr:
            self.protein.disulphide_links()
        self.assertEqual(("Not implemented in 1BPA model",), valerr.exception.args)

    def test_centre_of_mass(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.096429, 1.751268, 0.055625])
        actual_position = self.protein.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position,rtol=1e-6)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.0288, 1.5665, 0.0623])
        actual_position = self.protein.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position)

    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {'max': 6.582, 'x': 6.429, 'y': 6.582, 'z': 0.83}
        self.assertDictEqual(expected_dict, self.protein.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {'min': -6.145, 'x': -6.145, 'y': -2.815, 'z': -0.366}
        self.assertDictEqual(expected_dict, self.protein.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([12.574,  9.397,  1.196])
        np.testing.assert_allclose(
            self.protein.molecule_dimensions, expected_dimensions
        )

    def test_molecule_length(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_length = 19.0
        actual_length = self.protein.molecule_length
        self.assertAlmostEqual(expected_length, actual_length)

    def test_translate(self):
        """Test expected information polymer was generated.

        Returns
        -------
        None.

        """
        translated_protein = self.protein.translate([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_protein, translated_protein)

    def test_translate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.protein.translate_self([0.0, 0.0, 3.0])
        self.assertEqual(self.translated_protein, self.protein)

    def test_rotate(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        rotated_protein = self.protein.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_protein, rotated_protein)

    def test_rotate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.protein.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_protein, self.protein)

    def test_create_copy(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        protein_copy = self.protein.create_copy(
            bead_id_start=5,
            monomer_id_start=5,
            chain_id="A",
            potentials=copy.deepcopy(self.potentials),
        )

        expected_pdb = """ATOM      6  DS  ALX A   6       6.429   1.404   0.830  1.00  0.00
ATOM      7  DS  ALX A   7       5.648  -2.815  -0.102  1.00  0.00
ATOM      8  DF  ALX A   8       3.011   0.044  -0.260  1.00  0.00
ATOM      9  DA  ALX A   9      -1.955   1.173  -0.366  1.00  0.00
ATOM     10  DM  ALX A  10      -6.145  -0.596   0.521  1.00  0.00
ATOM     11  F   PHE A   6       0.000   0.000   0.000  1.00  0.00
ATOM     12  M   MET A   7       3.800   0.000   0.000  1.00  0.00
ATOM     13  G   GLY A   8       5.700   3.291   0.000  1.00  0.00
ATOM     14  L   LEU A   9       3.800   6.582   0.000  1.00  0.00
ATOM     15  K   LYS A  10       0.000   6.582   0.000  1.00  0.00
CONECT    6    7
CONECT    6    8
CONECT    7    8
CONECT    8    9
CONECT    9   10
CONECT   10   11
CONECT   11   12
CONECT   12   13
CONECT   13   14
CONECT   14   15
TER
"""
        self.assertEqual(expected_pdb, protein_copy.to_pdb())

    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """ATOM      1  DS  ALX A   1       6.429   1.404   0.830  1.00  0.00
ATOM      2  DS  ALX A   2       5.648  -2.815  -0.102  1.00  0.00
ATOM      3  DF  ALX A   3       3.011   0.044  -0.260  1.00  0.00
ATOM      4  DA  ALX A   4      -1.955   1.173  -0.366  1.00  0.00
ATOM      5  DM  ALX A   5      -6.145  -0.596   0.521  1.00  0.00
ATOM      6  F   PHE A   6       0.000   0.000   0.000  1.00  0.00
ATOM      7  M   MET A   7       3.800   0.000   0.000  1.00  0.00
ATOM      8  G   GLY A   8       5.700   3.291   0.000  1.00  0.00
ATOM      9  L   LEU A   9       3.800   6.582   0.000  1.00  0.00
ATOM     10  K   LYS A  10       0.000   6.582   0.000  1.00  0.00
CONECT    1    2
CONECT    1    3
CONECT    2    3
CONECT    3    4
CONECT    4    5
CONECT    5    6
CONECT    6    7
CONECT    7    8
CONECT    8    9
CONECT    9   10
TER
"""
        self.assertEqual(expected_pdb, self.protein.to_pdb())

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
ATOM      5  DM  ALX A   5      -6.145  -0.596   0.521  1.00  0.00
ATOM      6  F   PHE A   6       0.000   0.000   0.000  1.00  0.00
ATOM      7  M   MET A   7       3.800   0.000   0.000  1.00  0.00
ATOM      8  G   GLY A   8       5.700   3.291   0.000  1.00  0.00
ATOM      9  L   LEU A   9       3.800   6.582   0.000  1.00  0.00
ATOM     10  K   LYS A  10       0.000   6.582   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.protein.beads_to_pdb())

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
CONECT    4    5
CONECT    5    6
CONECT    6    7
CONECT    7    8
CONECT    8    9
CONECT    9   10"""
        self.assertMultiLineEqual(expected_bonds, self.protein.bonds_to_pdb())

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
6 	 F 	 6 	 PHE 	 F 	 6
7 	 M 	 7 	 MET 	 M 	 7
8 	 G 	 8 	 GLY 	 G 	 8
9 	 L 	 9 	 LEU 	 L 	 9
10 	 K 	 10 	 LYS 	 K 	 10

[ bonds ]
; i  j funct   c0       c1
6 	 7 	 1 	 0.380 	 8038.000
7 	 8 	 1 	 0.380 	 8038.000
8 	 9 	 1 	 0.380 	 8038.000
9 	 10 	 1 	 0.380 	 8038.000
1 	 2 	 1 	 0.440 	 10000.000
1 	 3 	 1 	 0.380 	 10000.000
2 	 3 	 1 	 0.380 	 10000.000
3 	 4 	 1 	 0.510 	 10000.000
4 	 5 	 1 	 0.460 	 10000.000
5 	 6 	 1 	 0.500 	 10000.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
6 	 7 	 8 	 8 	 3 	 1
7 	 8 	 9 	 8 	 1 	 1
8 	 9 	 10 	 8 	 3 	 1
1 	 3 	 4 	 1 	 143.000 	 1000.000
2 	 3 	 4 	 1 	 143.000 	 1000.000
3 	 4 	 5 	 1 	 142.500 	 1000.000
4 	 5 	 6 	 1 	 90.000 	 1000.000
5 	 6 	 7 	 1 	 90.000 	 1000.000

[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
6 	 7 	 8 	 9 	 8 	 31 	 1
7 	 8 	 9 	 10 	 8 	 13 	 1

"""
        self.assertMultiLineEqual(expected_itp, self.protein.to_itp("Nup49"))

    def test_beads_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """1 	 DS 	 1 	 ALX 	 DS 	 1
2 	 DS 	 2 	 ALX 	 DS 	 2
3 	 DF 	 3 	 ALX 	 DF 	 3
4 	 DA 	 4 	 ALX 	 DA 	 4
5 	 DM 	 5 	 ALX 	 DM 	 5
6 	 F 	 6 	 PHE 	 F 	 6
7 	 M 	 7 	 MET 	 M 	 7
8 	 G 	 8 	 GLY 	 G 	 8
9 	 L 	 9 	 LEU 	 L 	 9
10 	 K 	 10 	 LYS 	 K 	 10"""
        self.assertMultiLineEqual(expected_beads, self.protein.beads_to_itp())

    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """6 	 7 	 1 	 0.380 	 8038.000
7 	 8 	 1 	 0.380 	 8038.000
8 	 9 	 1 	 0.380 	 8038.000
9 	 10 	 1 	 0.380 	 8038.000
1 	 2 	 1 	 0.440 	 10000.000
1 	 3 	 1 	 0.380 	 10000.000
2 	 3 	 1 	 0.380 	 10000.000
3 	 4 	 1 	 0.510 	 10000.000
4 	 5 	 1 	 0.460 	 10000.000
5 	 6 	 1 	 0.500 	 10000.000"""
        self.assertMultiLineEqual(expected_bonds, self.protein.bonds_to_itp())

    def test_angles_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_angles = """[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
6 	 7 	 8 	 8 	 3 	 1
7 	 8 	 9 	 8 	 1 	 1
8 	 9 	 10 	 8 	 3 	 1
1 	 3 	 4 	 1 	 143.000 	 1000.000
2 	 3 	 4 	 1 	 143.000 	 1000.000
3 	 4 	 5 	 1 	 142.500 	 1000.000
4 	 5 	 6 	 1 	 90.000 	 1000.000
5 	 6 	 7 	 1 	 90.000 	 1000.000"""
        self.assertMultiLineEqual(expected_angles, self.protein.angles_to_itp())

    def test_dihedrals_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_dihedrals = """[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
6 	 7 	 8 	 9 	 8 	 31 	 1
7 	 8 	 9 	 10 	 8 	 13 	 1"""
        self.assertMultiLineEqual(expected_dihedrals, self.protein.dihedrals_to_itp())

    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {
            "MOLECULE": ['6', '7', '8', '9', '10', "1", "2", "3", "4", "5"],
            "CHAIN": ['7', '8', '9', '1', '2', '3', '4', '5'],
            "RK": ["10"],
            "FYW": ["6"],
        }
        actual_ndx_dict = self.protein.to_ndx()
        self.assertDictEqual(expected_ndx_dict, actual_ndx_dict)

    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_str = r"{'name': 'Nup49', 'potentials': {'1BPABONDING': {'constants': {'kb': Quantity(value=8038, unit=kilojoule/(nanometer**2*mole)), 'b0': Quantity(value=0.38, unit=nanometer)}, 'parameters': ['r'], 'potential_type': ('BONDED', 'UniformHarmonicBondPotential'), 'functional_form': 'kb(r-b0)^2'}, '1BPAANGULAR': {'constants': {}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'OnebpaAnglePotential'), 'functional_form': 'tabulated'}, '1BPADIHEDRAL': {'constants': {}, 'parameters': ['phi'], 'potential_type': ('DIHEDRAL', 'OnebpaDihedralPotential'), 'functional_form': 'tabulated'}, 'LABELBONDING': {'constants': {}, 'parameters': ['r'], 'potential_type': ('BONDED', 'LabelBondedPotential'), 'functional_form': 'kb(r-b0)^2'}, 'LABELANGULAR': {'constants': {'k_theta': Quantity(value=1000, unit=kilojoule/(mole*radian**2))}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'LabelAnglePotential'), 'functional_form': 'Harmonic'}, 'NONBONDED': {'constants': {}, 'parameters': ['r'], 'potential_type': ('NONBONDED', 'OnebpaNonbondedCationPiPotential'), 'functional_form': ''}}, 'monomers': {5: {'beads': {5: {'name': 'PHE', 'position': array([0., 0., 0.]), 'mass': 124, 'charge': 0, 'id': 5, 'diameter': 0.6}}, 'monomer ID': 5, 'residue': 'PHE', 'chain_position': 6, 'internal_bonds': None}, 6: {'beads': {6: {'name': 'MET', 'position': array([3.8, 0. , 0. ]), 'mass': 124, 'charge': 0, 'id': 6, 'diameter': 0.6}}, 'monomer ID': 6, 'residue': 'MET', 'chain_position': 7, 'internal_bonds': None}, 7: {'beads': {7: {'name': 'GLY', 'position': array([5.7  , 3.291, 0.   ]), 'mass': 124, 'charge': 0, 'id': 7, 'diameter': 0.6}}, 'monomer ID': 7, 'residue': 'GLY', 'chain_position': 8, 'internal_bonds': None}, 8: {'beads': {8: {'name': 'LEU', 'position': array([3.8  , 6.582, 0.   ]), 'mass': 124, 'charge': 0, 'id': 8, 'diameter': 0.6}}, 'monomer ID': 8, 'residue': 'LEU', 'chain_position': 9, 'internal_bonds': None}, 9: {'beads': {9: {'name': 'LYS', 'position': array([0.   , 6.582, 0.   ]), 'mass': 124, 'charge': 1, 'id': 9, 'diameter': 0.6}}, 'monomer ID': 9, 'residue': 'LYS', 'chain_position': 10, 'internal_bonds': None}}, 'bonds': {5: [6, 4], 6: [5, 7], 7: [6, 8], 8: [7, 9], 9: [8], 0: [1, 2], 1: [0, 2], 2: [0, 1, 3], 3: [2, 4], 4: [3, 5]}}"
        actual_dict = self.protein.serialize()
        self.assertMultiLineEqual(expected_str, str(actual_dict))
