# -*- coding: utf-8 -*-
"""
Script containing OnebpaProtein class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import copy
import networkx as nx
import numpy as np
from openmm import unit
from openmm.vec3 import Vec3
import openmm as mm
import bpmsimulator.utils.geometryutils as geometryutils
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.domain.onebpacationpidomain import OnebpaCationPiDomain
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
        self.monomers = {
            0: OnebpaMonomer("PHE", [0.0, 0.0, 0.0], 0, 1),
            1: OnebpaMonomer("MET", [3.800, 0.0, 0.0], 1, 2),
            2: OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 2, 3),
            3: OnebpaMonomer("LEU", [3.800, 6.582, 0.0], 3, 4),
            4: OnebpaMonomer("LYS", [0.0, 6.582, 0.0], 4, 5),
        }
        self.translated_monomers = {
            0: OnebpaMonomer("PHE", [0.0, 0.0, 3.0], 0, 1),
            1: OnebpaMonomer("MET", [3.800, 0.0, 3.0], 1, 2),
            2: OnebpaMonomer("GLY", [5.700, 3.291, 3.0], 2, 3),
            3: OnebpaMonomer("LEU", [3.800, 6.582, 3.0], 3, 4),
            4: OnebpaMonomer("LYS", [0.0, 6.582, 3.0], 4, 5),
        }
        self.rotated_monomers = {
            0: OnebpaMonomer("PHE", [0.0, 0.0, 0.0], 0, 1),
            1: OnebpaMonomer("MET", [-3.800, 0.0, 0.0], 1, 2),
            2: OnebpaMonomer("GLY", [-5.700, -3.291, 0.0], 2, 3),
            3: OnebpaMonomer("LEU", [-3.800, -6.582, 0.0], 3, 4),
            4: OnebpaMonomer("LYS", [0.0, -6.582, 0.0], 4, 5),
        }

        self.beads = {
            self.monomers[i].beads[0].id: self.monomers[i].beads[0]
            for i in self.monomers.keys()
        }
        self.domainbondmap = DomainBondMap({0: {1: {}}, 1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {}})
        self.bondmap = BondMap(domainmaps={"Nup49":self.domainbondmap}, domain_connections={})
        self.potentials = DEFAULT_POTENTIALS
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 0, 1]), 180
        )
        self.domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.translated_domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.translated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.rotated_domain = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.rotated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.protein = OneBPAMultiDomainCationPiGlycoProtein(
            "Nup49",
            domains={self.domain.name: self.domain},
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            )
        self.translated_protein = OneBPAMultiDomainCationPiGlycoProtein(
            "Nup49",
            domains={self.translated_domain.name: self.translated_domain},
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            )
        self.rotated_protein = OneBPAMultiDomainCationPiGlycoProtein(
            "Nup49",
            domains={self.rotated_domain.name: self.rotated_domain},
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
        expected_dict = {"start": 0, "end": 4}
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
            0: [0.0, 0.0, 0.0],
            1: [3.800, 0.0, 0.0],
            2: [5.700, 3.291, 0.0],
            3: [3.800, 6.582, 0.0],
            4: [0.0, 6.582, 0.0],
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
        expected_masses = {0: 124.0, 1: 124.0, 2: 124.0, 3: 124.0, 4: 124.0}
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
        expected_masses = np.array([124.0, 124.0, 124.0, 124.0, 124.0])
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
            [0, 1],
            [1, 2],
            [2, 3],
            [
                3,
                4,
            ],
        ]
        self.assertListEqual(expected_list, self.protein.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1, 2], [1, 2, 3], [2, 3, 4]]
        self.assertListEqual(expected_list, self.protein.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1, 2, 3], [1, 2, 3, 4]]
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
        expected_position = np.array([2.66, 3.291, 0.0])
        actual_position = self.protein.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([2.66, 3.291, 0.0])
        actual_position = self.protein.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position)

    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 5.7, "y": 6.582, "z": 0.0, "max": 6.582}
        self.assertDictEqual(expected_dict, self.protein.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 0.0, "y": 0.0, "z": 0.0, "min": 0.0}
        self.assertDictEqual(expected_dict, self.protein.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([5.7, 6.582, 0.0])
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

        expected_pdb = """ATOM      6  F   PHE A   1       0.000   0.000   0.000  1.00  0.00
ATOM      7  M   MET A   2       3.800   0.000   0.000  1.00  0.00
ATOM      8  G   GLY A   3       5.700   3.291   0.000  1.00  0.00
ATOM      9  L   LEU A   4       3.800   6.582   0.000  1.00  0.00
ATOM     10  K   LYS A   5       0.000   6.582   0.000  1.00  0.00
CONECT    6    7
CONECT    7    8
CONECT    8    9
CONECT    9   10
TER
"""
        self.assertEqual(expected_pdb, protein_copy.to_pdb())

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
CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5
TER
"""
        self.assertEqual(expected_pdb, self.protein.to_pdb())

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
ATOM      5  K   LYS A   5       0.000   6.582   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.protein.beads_to_pdb())

    def test_bonds_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5"""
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
1 	 F 	 1 	 PHE 	 F 	 1
2 	 M 	 2 	 MET 	 M 	 2
3 	 G 	 3 	 GLY 	 G 	 3
4 	 L 	 4 	 LEU 	 L 	 4
5 	 K 	 5 	 LYS 	 K 	 5

[ bonds ]
; i  j funct   c0       c1
1 	 2 	 1 	 0.380 	 8038.000
2 	 3 	 1 	 0.380 	 8038.000
3 	 4 	 1 	 0.380 	 8038.000
4 	 5 	 1 	 0.380 	 8038.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 8 	 3 	 1
2 	 3 	 4 	 8 	 1 	 1
3 	 4 	 5 	 8 	 3 	 1

[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
1 	 2 	 3 	 4 	 8 	 31 	 1
2 	 3 	 4 	 5 	 8 	 13 	 1

"""
        self.assertMultiLineEqual(expected_itp, self.protein.to_itp("Nup49"))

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
5 	 K 	 5 	 LYS 	 K 	 5"""
        self.assertMultiLineEqual(expected_monomers, self.protein.monomers_to_itp())

    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """1 	 2 	 1 	 0.380 	 8038.000
2 	 3 	 1 	 0.380 	 8038.000
3 	 4 	 1 	 0.380 	 8038.000
4 	 5 	 1 	 0.380 	 8038.000"""
        self.assertMultiLineEqual(expected_bonds, self.protein.bonds_to_itp())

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
3 	 4 	 5 	 8 	 3 	 1"""
        self.assertMultiLineEqual(expected_angles, self.protein.angles_to_itp())

    def test_dihedrals_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_dihedrals = """[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
1 	 2 	 3 	 4 	 8 	 31 	 1
2 	 3 	 4 	 5 	 8 	 13 	 1"""
        self.assertMultiLineEqual(expected_dihedrals, self.protein.dihedrals_to_itp())

    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {
            "MOLECULE": ["1", "2", "3", "4", "5"],
            "CHAIN": ["2", "3", "4"],
            "RK": ["5"],
            "FYW": ["1"],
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
        expected_str = r"{'name': 'Nup49', 'potentials': {'BONDING': {'constants': {'kb': Quantity(value=8038, unit=kilojoule/(nanometer**2*mole)), 'b0': Quantity(value=0.38, unit=nanometer)}, 'parameters': ['r'], 'potential_type': ('BONDED', 'UniformHarmonicBondPotential'), 'functional_form': 'kb(r-b0)^2'}, 'ANGULAR': {'constants': {}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'OnebpaAnglePotential'), 'functional_form': 'tabulated'}, 'DIHEDRAL': {'constants': {}, 'parameters': ['phi'], 'potential_type': ('DIHEDRAL', 'OnebpaDihedralPotential'), 'functional_form': 'tabulated'}, 'NONBONDED': {'constants': {}, 'parameters': ['r'], 'potential_type': ('NONBONDED', 'OnebpaNonbondedCationPiPotential'), 'functional_form': ''}}, 'monomers': {0: {'beads': {0: {'name': 'PHE', 'position': array([0., 0., 0.]), 'mass': 124, 'charge': 0, 'id': 0, 'diameter': 0.6}}, 'monomer ID': 0, 'residue': 'PHE', 'chain_position': 1, 'internal_bonds': None}, 1: {'beads': {1: {'name': 'MET', 'position': array([3.8, 0. , 0. ]), 'mass': 124, 'charge': 0, 'id': 1, 'diameter': 0.6}}, 'monomer ID': 1, 'residue': 'MET', 'chain_position': 2, 'internal_bonds': None}, 2: {'beads': {2: {'name': 'GLY', 'position': array([5.7  , 3.291, 0.   ]), 'mass': 124, 'charge': 0, 'id': 2, 'diameter': 0.6}}, 'monomer ID': 2, 'residue': 'GLY', 'chain_position': 3, 'internal_bonds': None}, 3: {'beads': {3: {'name': 'LEU', 'position': array([3.8  , 6.582, 0.   ]), 'mass': 124, 'charge': 0, 'id': 3, 'diameter': 0.6}}, 'monomer ID': 3, 'residue': 'LEU', 'chain_position': 4, 'internal_bonds': None}, 4: {'beads': {4: {'name': 'LYS', 'position': array([0.   , 6.582, 0.   ]), 'mass': 124, 'charge': 1, 'id': 4, 'diameter': 0.6}}, 'monomer ID': 4, 'residue': 'LYS', 'chain_position': 5, 'internal_bonds': None}}, 'bonds': {0: [1], 1: [0, 2], 2: [1, 3], 3: [2, 4], 4: [3]}}"
        actual_dict = self.protein.serialize()
        self.assertMultiLineEqual(expected_str, str(actual_dict))
