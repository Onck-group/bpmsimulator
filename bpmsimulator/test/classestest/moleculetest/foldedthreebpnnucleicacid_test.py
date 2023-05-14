# -*- coding: utf-8 -*-
"""
Script containing ThreeBPNNucleicAcid class test case.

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
from bpmsimulator.classes.molecule.foldedthreebpnnucleicacid import (
    FoldedThreeBPNNucleicAcid,
)
from bpmsimulator.classes.monomer.threebpnmonomer import ThreebpnMonomer
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.potential.threebpn.threebpnbondedpotential import (
    ThreebpnBondedPotential,
)
from bpmsimulator.classes.potential.threebpn.threebpnanglepotential import (
    ThreeBPNAnglePotential,
)
from bpmsimulator.classes.potential.threebpn.threebpncoulombpotential import (
    ThreebpnCoulombPotential,
)
from bpmsimulator.classes.potential.threebpn.threebpndispersionpotential import (
    ThreebpnDispersionPotential,
)
from bpmsimulator.classes.potential.threebpn.threebpnnonbondedpotential import (
    ThreebpnNonbondedPotential,
)


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class FoldedThreeBPNNucleicAcidTestCase(unittest.TestCase):
    """Test case for ThreeBPNNucleicAcid."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        self.coord_arrays = [
            np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 3.9], [4.5, 0.0, 0.0]]),
            np.array(
                [[0.0, 0.0, 1 * 7.8], [0.0, 0.0, 3.9 + 1 * 7.8], [4.5, 0.0, 1 * 7.8]]
            ),
            np.array(
                [[0.0, 0.0, 2 * 7.8], [0.0, 0.0, 3.9 + 2 * 7.8], [4.5, 0.0, 2 * 7.8]]
            ),
        ]

        self.monomers = {
            0: ThreebpnMonomer.from_position_array("A", self.coord_arrays[2], 0),
            1: ThreebpnMonomer.from_position_array(
                "A", self.coord_arrays[1], 1, bead_start_index=3
            ),
            2: ThreebpnMonomer.from_position_array(
                "A", self.coord_arrays[0], 2, bead_start_index=6
            ),
        }

        translated_coord_arrays = [
            np.array([[0.0, 2.0, 0.0], [0.0, 2.0, 3.9], [4.5, 2.0, 0.0]]),
            np.array(
                [[0.0, 2.0, 1 * 7.8], [0.0, 2.0, 3.9 + 1 * 7.8], [4.5, 2.0, 1 * 7.8]]
            ),
            np.array(
                [[0.0, 2.0, 2 * 7.8], [0.0, 2.0, 3.9 + 2 * 7.8], [4.5, 2.0, 2 * 7.8]]
            ),
        ]
        self.translated_monomers = {
            0: ThreebpnMonomer.from_position_array("A", translated_coord_arrays[2], 0),
            1: ThreebpnMonomer.from_position_array(
                "A", translated_coord_arrays[1], 1, bead_start_index=3
            ),
            2: ThreebpnMonomer.from_position_array(
                "A", translated_coord_arrays[0], 2, bead_start_index=6
            ),
        }
        rotated_coord_arrays = [
            np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -3.9], [-4.5, 0.0, 0.0]]),
            np.array(
                [
                    [0.0, 0.0, -1 * 7.8],
                    [0.0, 0.0, -3.9 - 1 * 7.8],
                    [-4.5, 0.0, -1 * 7.8],
                ]
            ),
            np.array(
                [
                    [0.0, 0.0, -2 * 7.8],
                    [0.0, 0.0, -3.9 - 2 * 7.8],
                    [-4.5, 0.0, -2 * 7.8],
                ]
            ),
        ]
        self.rotated_monomers = {
            0: ThreebpnMonomer.from_position_array("A", rotated_coord_arrays[2], 0),
            1: ThreebpnMonomer.from_position_array(
                "A", rotated_coord_arrays[1], 1, bead_start_index=3
            ),
            2: ThreebpnMonomer.from_position_array(
                "A", rotated_coord_arrays[0], 2, bead_start_index=6
            ),
        }
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 1, 0]), 180
        )
        self.bondmap = DomainBondMap(
            {
                0: {1: {}},
                1: {2: {}, 3: {}},
                2: {},
                3: {4: {}},
                4: {5: {}, 6: {}},
                5: {},
                6: {7: {}},
                7: {8: {}},
                8: {},
            }
        )
        self.split_nb_potentials = {
            "BONDING": ThreebpnBondedPotential(),
            "ANGULAR": ThreeBPNAnglePotential(),
            "COULOMB": ThreebpnCoulombPotential(150, 300),
            "DISPERSION": ThreebpnDispersionPotential(),
        }
        self.potentials = {
            "BONDING": ThreebpnBondedPotential(),
            "ANGULAR": ThreeBPNAnglePotential(),
            "NONBONDED": ThreebpnNonbondedPotential(150, 300),
        }
        self.nucleicacid = FoldedThreeBPNNucleicAcid(
            "A3",
            monomers=self.monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            chain_id=0,
            molecule_id=0,
            update_potential_values=True,
            constraint_distance=0.5,
        )
        self.translated_nucleicacid = FoldedThreeBPNNucleicAcid(
            "A3",
            monomers=self.translated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            chain_id=0,
            molecule_id=0,
            constraint_distance=0.5,
        )
        self.rotated_nucleicacid = FoldedThreeBPNNucleicAcid(
            "A3",
            monomers=self.rotated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
            chain_id=0,
            molecule_id=0,
            constraint_distance=0.5,
        )
        self.split_nb_nucleicacid = FoldedThreeBPNNucleicAcid(
            "A3",
            monomers=self.monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.split_nb_potentials),
            chain_id=0,
            molecule_id=0,
            update_potential_values=True,
            constraint_distance=0.5,
        )
        self.beads = {}
        for monomer in self.monomers.values():
            self.beads.update({bead.id: bead for bead in monomer.beads})

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        del self.potentials
        del self.nucleicacid
        del self.translated_nucleicacid
        del self.rotated_nucleicacid

    def test_has_same_topology(self):
        """Test expected information is compared.

        Returns
        -------
        None.

        """
        self.assertTrue(self.nucleicacid.has_same_topology(self.nucleicacid))
        self.assertTrue(self.nucleicacid.has_same_topology(self.rotated_nucleicacid))
        self.assertTrue(self.nucleicacid.has_same_topology(self.translated_nucleicacid))

    def test_monomers(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.nucleicacid.monomers)

    def test_beads(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.beads, self.nucleicacid.beads)

    def test_bead_index_range(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        expected_dict = {"start": 0, "end": 8}
        self.assertDictEqual(expected_dict, self.nucleicacid.bead_index_range)

    def test_residues(self):
        """Test expected infomration is stored.

        Returns
        -------
        None.

        """
        self.assertDictEqual(self.monomers, self.nucleicacid.residues())

    def test_particle_positions(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_positions = {
            0: [0.0, 0.0, 15.6],
            1: [0.0, 0.0, 19.5],
            2: [4.5, 0.0, 15.6],
            3: [0.0, 0.0, 7.8],
            4: [0.0, 0.0, 11.7],
            5: [4.5, 0.0, 7.8],
            6: [0.0, 0.0, 0.0],
            7: [0.0, 0.0, 3.9],
            8: [4.5, 0.0, 0.0],
        }
        actual_positions = self.nucleicacid.particle_positions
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
                [0.0, 0.0, 15.6],
                [0.0, 0.0, 19.5],
                [4.5, 0.0, 15.6],
                [0.0, 0.0, 7.8],
                [0.0, 0.0, 11.7],
                [4.5, 0.0, 7.8],
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 3.9],
                [4.5, 0.0, 0.0],
            ]
        )
        np.testing.assert_allclose(
            self.nucleicacid.ordered_particle_positions, expected_positions
        )

    def test_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = {
            0: 100.0,
            1: 100.0,
            2: 100.0,
            3: 100.0,
            4: 100.0,
            5: 100.0,
            6: 100.0,
            7: 100.0,
            8: 100.0,
        }
        actual_masses = self.nucleicacid.particle_masses
        for bead_id, bead_mass in actual_masses.items():
            with self.subTest(bead_id=bead_id):
                self.assertAlmostEqual(expected_masses[bead_id], bead_mass)

    def test_ordered_particle_masses(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_masses = np.array([100, 100, 100, 100, 100, 100, 100, 100, 100])
        np.testing.assert_allclose(
            self.nucleicacid.ordered_particle_masses, expected_masses
        )

    def test_bondmap(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.assertEqual(self.bondmap.bondmap.adj, self.nucleicacid.bondmap.bondmap.adj)

    def test_potentials(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        for pot_type, potential in self.nucleicacid.potentials.items():
            self.assertDictEqual(
                self.potentials[pot_type].serialize(), potential.serialize()
            )

    def test_bonding_pairs(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [[0, 1], [1, 2], [1, 3], [3, 4], [4, 5], [4, 6], [6, 7], [7, 8]]
        self.assertListEqual(expected_list, self.nucleicacid.bonding_pairs)

    def test_angular_trios(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
            [0, 1, 2],
            [0, 1, 3],
            [1, 3, 4],
            [2, 1, 3],
            [3, 4, 5],
            [3, 4, 6],
            [4, 6, 7],
            [5, 4, 6],
            [6, 7, 8],
        ]
        self.assertListEqual(expected_list, self.nucleicacid.angular_trios)

    def test_dihedral_quartets(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
            [0, 1, 3, 4],
            [1, 3, 4, 5],
            [1, 3, 4, 6],
            [2, 1, 3, 4],
            [3, 4, 6, 7],
            [4, 6, 7, 8],
            [5, 4, 6, 7],
        ]
        self.assertListEqual(expected_list, self.nucleicacid.dihedral_quartets)

    def test_adjacent_bases(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_list = [
            [2, 5],
            [5, 8],
        ]
        actual_list = self.nucleicacid.adjacent_bases
        self.assertListEqual(expected_list, actual_list)

    def test_openmm_topology_chain(self):
        """Test expected topolgy is produced.

        Returns
        -------
        None.

        """
        actual_topology, actual_chain = self.nucleicacid.openmm_topology_chain
        self.assertEqual(3, len(list(actual_topology.residues())))
        self.assertEqual(9, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(3, len(list(actual_chain.residues())))
        self.assertEqual(9, len(list(actual_chain.atoms())))
        self.assertEqual(8, len(list(actual_topology.bonds())))

    def test_update_potentials(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            8,
            self.split_nb_nucleicacid.potentials[
                "BONDING"
            ].openmm_potential.getNumBonds(),
        )
        self.assertEqual(
            9,
            self.split_nb_nucleicacid.potentials[
                "ANGULAR"
            ].openmm_potential.getNumAngles(),
        )
        self.assertEqual(
            9,
            self.split_nb_nucleicacid.potentials[
                "DISPERSION"
            ].openmm_potential.getNumParticles(),
        )
        self.assertEqual(
            9,
            self.split_nb_nucleicacid.potentials[
                "COULOMB"
            ].openmm_potential.getNumParticles(),
        )

    def test__update_angle_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """

        self.assertEqual(
            9, self.nucleicacid.potentials["ANGULAR"].openmm_potential.getNumAngles()
        )
        expected_potential = """"""

    def test__update_bond_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """
        LOGGER.info(
            "Potential XML: %s",
            mm.XmlSerializer.serialize(self.potentials["BONDING"].openmm_potential),
        )
        LOGGER.info(
            "Protein Potential XML: %s",
            mm.XmlSerializer.serialize(
                self.nucleicacid.potentials["BONDING"].openmm_potential
            ),
        )

        self.assertEqual(
            8, self.nucleicacid.potentials["BONDING"].openmm_potential.getNumBonds()
        )

    def test__update_coulomb_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """

        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="2.5" energy="step(r - 0.3) *potential;&#x0A;    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss" forceGroup="4" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="charge"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="1.2732761593863513" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169688e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1="-1"/>
		<Particle param1="0"/>
		<Particle param1="0"/>
		<Particle param1="-1"/>
		<Particle param1="0"/>
		<Particle param1="0"/>
		<Particle param1="-1"/>
		<Particle param1="0"/>
		<Particle param1="0"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="0" p2="1"/>
		<Exclusion p1="1" p2="2"/>
		<Exclusion p1="1" p2="3"/>
		<Exclusion p1="3" p2="4"/>
		<Exclusion p1="4" p2="5"/>
		<Exclusion p1="4" p2="6"/>
		<Exclusion p1="6" p2="7"/>
		<Exclusion p1="7" p2="8"/>
		<Exclusion p1="0" p2="2"/>
		<Exclusion p1="0" p2="3"/>
		<Exclusion p1="1" p2="4"/>
		<Exclusion p1="2" p2="3"/>
		<Exclusion p1="3" p2="5"/>
		<Exclusion p1="3" p2="6"/>
		<Exclusion p1="4" p2="7"/>
		<Exclusion p1="5" p2="6"/>
		<Exclusion p1="6" p2="8"/>
	</Exclusions>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        LOGGER.info(
            "Potential XML: %s",
            mm.XmlSerializer.serialize(
                self.split_nb_nucleicacid.potentials["COULOMB"].openmm_potential
            ),
        )
        self.assertEqual(
            9,
            self.split_nb_nucleicacid.potentials[
                "COULOMB"
            ].openmm_potential.getNumParticles(),
        )
        self.assertEqual(
            17,
            self.split_nb_nucleicacid.potentials[
                "COULOMB"
            ].openmm_potential.getNumExclusions(),
        )
        self.assertMultiLineEqual(
            expected_xml,
            mm.XmlSerializer.serialize(
                self.split_nb_nucleicacid.potentials["COULOMB"].openmm_potential
            ),
        )

    def test__update_dispersion_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="2.5" energy="4*epsilon*((sigma/r)^12-(sigma/r)^6);&#x0A;sigma=0.5*(sigma1+sigma2);&#x0A;epsilon=sqrt(epsilon1*epsilon2)" forceGroup="5" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="sigma"/>
		<Parameter name="epsilon"/>
	</PerParticleParameters>
	<GlobalParameters/>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1=".6" param2=".1"/>
		<Particle param1=".6" param2=".1"/>
		<Particle param1=".6" param2=".1"/>
		<Particle param1=".6" param2=".1"/>
		<Particle param1=".6" param2=".1"/>
		<Particle param1=".6" param2=".1"/>
		<Particle param1=".6" param2=".1"/>
		<Particle param1=".6" param2=".1"/>
		<Particle param1=".6" param2=".1"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="0" p2="1"/>
		<Exclusion p1="1" p2="2"/>
		<Exclusion p1="1" p2="3"/>
		<Exclusion p1="3" p2="4"/>
		<Exclusion p1="4" p2="5"/>
		<Exclusion p1="4" p2="6"/>
		<Exclusion p1="6" p2="7"/>
		<Exclusion p1="7" p2="8"/>
		<Exclusion p1="0" p2="2"/>
		<Exclusion p1="0" p2="3"/>
		<Exclusion p1="1" p2="4"/>
		<Exclusion p1="2" p2="3"/>
		<Exclusion p1="3" p2="5"/>
		<Exclusion p1="3" p2="6"/>
		<Exclusion p1="4" p2="7"/>
		<Exclusion p1="5" p2="6"/>
		<Exclusion p1="6" p2="8"/>
	</Exclusions>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        self.assertEqual(
            9,
            self.split_nb_nucleicacid.potentials[
                "DISPERSION"
            ].openmm_potential.getNumParticles(),
        )
        self.assertEqual(
            17,
            self.split_nb_nucleicacid.potentials[
                "DISPERSION"
            ].openmm_potential.getNumExclusions(),
        )
        self.assertMultiLineEqual(
            expected_xml,
            mm.XmlSerializer.serialize(
                self.split_nb_nucleicacid.potentials["DISPERSION"].openmm_potential
            ),
        )

    def test_openmm_chain_positions(self):
        """Test expected positions are returned.

        Returns
        -------
        None.

        """
        expected_positions = [
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=15.6), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=19.5), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=4.5, y=0.0, z=15.6), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=7.8), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=11.7), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=4.5, y=0.0, z=7.8), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=0.0), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=3.9), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=4.5, y=0.0, z=0.0), unit=unit.angstrom),
        ]
        self.assertListEqual(
            expected_positions, self.nucleicacid.openmm_chain_positions
        )

    def test_centre_of_mass(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([1.5, 0.0, 9.1])
        actual_position = self.nucleicacid.centre_of_mass
        np.testing.assert_allclose(actual_position, expected_position, rtol=1e-5)

    def test_geometric_centroid(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_position = np.array([1.5, 0.0, 9.1])
        actual_position = self.nucleicacid.geometric_centroid
        np.testing.assert_allclose(actual_position, expected_position)

    def test_maximum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 4.5, "y": 0.0, "z": 19.5, "max": 19.5}
        self.assertDictEqual(expected_dict, self.nucleicacid.maximum_coordinates)

    def test_minimum_coordinates(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dict = {"x": 0.0, "y": 0.0, "z": 0.0, "min": 0.0}
        self.assertDictEqual(expected_dict, self.nucleicacid.minimum_coordinates)

    def test_molecule_dimensions(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_dimensions = np.array([4.5, 0.0, 19.5])
        np.testing.assert_allclose(
            self.nucleicacid.molecule_dimensions, expected_dimensions
        )

    def test_molecule_length(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        expected_length = 23.4
        actual_length = self.nucleicacid.molecule_length
        self.assertAlmostEqual(expected_length, actual_length)

    def test_translate(self):
        """Test expected information polymer was generated.

        Returns
        -------
        None.

        """
        translated_nucleicacid = self.nucleicacid.translate([0.0, 2.0, 0.0])
        self.assertEqual(self.translated_nucleicacid, translated_nucleicacid)

    def test_translate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.nucleicacid.translate_self([0.0, 2.0, 0.0])
        self.assertEqual(self.translated_nucleicacid, self.nucleicacid)

    def test_rotate(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        rotated_nucleicacid = self.nucleicacid.rotate(self.rotation_matrix)
        self.assertEqual(self.rotated_nucleicacid, rotated_nucleicacid)

    def test_rotate_self(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        self.nucleicacid.rotate_self(self.rotation_matrix)
        self.assertEqual(self.rotated_nucleicacid, self.nucleicacid)

    def test_create_copy(self):
        """Test expected information was generated.

        Returns
        -------
        None.

        """
        nucleicacid_copy = self.nucleicacid.create_copy(
            monomer_id_start=3,
            bead_id_start=5,
            chain_id="A",
            potentials=copy.deepcopy(self.potentials),
        )
        LOGGER.info("Bead IDS: %s", nucleicacid_copy.beads.keys())
        actual_topology, actual_chain = nucleicacid_copy.openmm_topology_chain
        self.assertEqual(3, len(list(actual_topology.residues())))
        self.assertEqual(9, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(3, len(list(actual_chain.residues())))
        self.assertEqual(9, len(list(actual_chain.atoms())))
        self.assertEqual(8, len(list(actual_topology.bonds())))
        expected_pdb = """ATOM      6  NP  A   A   4       0.000   0.000  15.600  1.00  0.00
ATOM      7  NR  A   A   4       0.000   0.000  19.500  1.00  0.00
ATOM      8  NA  A   A   4       4.500   0.000  15.600  1.00  0.00
ATOM      9  NP  A   A   5       0.000   0.000   7.800  1.00  0.00
ATOM     10  NR  A   A   5       0.000   0.000  11.700  1.00  0.00
ATOM     11  NA  A   A   5       4.500   0.000   7.800  1.00  0.00
ATOM     12  NP  A   A   6       0.000   0.000   0.000  1.00  0.00
ATOM     13  NR  A   A   6       0.000   0.000   3.900  1.00  0.00
ATOM     14  NA  A   A   6       4.500   0.000   0.000  1.00  0.00
CONECT    6    7
CONECT    7    8
CONECT    7    9
CONECT    9   10
CONECT   10   11
CONECT   10   12
CONECT   12   13
CONECT   13   14
TER
"""
        self.assertMultiLineEqual(expected_pdb, nucleicacid_copy.to_pdb())
        expected_itp = """[ moleculetype ]
; Name      nrexcl
example	    3

[ atoms ]
; nr type resnr residue atom cgnr
1 	 NP 	 1 	 A 	 NP 	 1
2 	 NR 	 1 	 A 	 NR 	 2
3 	 NA 	 1 	 A 	 NA 	 3
4 	 NP 	 2 	 A 	 NP 	 4
5 	 NR 	 2 	 A 	 NR 	 5
6 	 NA 	 2 	 A 	 NA 	 6
7 	 NP 	 3 	 A 	 NP 	 7
8 	 NR 	 3 	 A 	 NR 	 8
9 	 NA 	 3 	 A 	 NA 	 9

[ bonds ]
; i  j funct   c0       c1
1 	 2 	 1 	 0.390 	 10000.000
2 	 3 	 1 	 0.586 	 10000.000
2 	 4 	 1 	 0.390 	 10000.000
4 	 5 	 1 	 0.390 	 10000.000
5 	 6 	 1 	 0.586 	 10000.000
5 	 7 	 1 	 0.390 	 10000.000
7 	 8 	 1 	 0.390 	 10000.000
8 	 9 	 1 	 0.586 	 10000.000
; Bonded Network to constrain system.
1 5 6 3.900000E-01 10000.000
4 8 6 3.900000E-01 10000.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 1 	 91.100 	 1000.000
1 	 2 	 4 	 1 	 113.100 	 1000.000
2 	 4 	 5 	 1 	 95.200 	 1000.000
3 	 2 	 4 	 1 	 100.800 	 1000.000
4 	 5 	 6 	 1 	 91.100 	 1000.000
4 	 5 	 7 	 1 	 113.100 	 1000.000
5 	 7 	 8 	 1 	 95.200 	 1000.000
6 	 5 	 7 	 1 	 100.800 	 1000.000
7 	 8 	 9 	 1 	 91.100 	 1000.000


[pairs]
; i j type V W
3    6    1    2.706510E+00    1.245558E+00
6    9    1    2.706510E+00    1.245558E+00

[exclusions]
;i j
3    6
6    9
"""
        self.assertMultiLineEqual(expected_itp, nucleicacid_copy.to_itp("example"))

    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """ATOM      1  NP  A   A   1       0.000   0.000  15.600  1.00  0.00
ATOM      2  NR  A   A   1       0.000   0.000  19.500  1.00  0.00
ATOM      3  NA  A   A   1       4.500   0.000  15.600  1.00  0.00
ATOM      4  NP  A   A   2       0.000   0.000   7.800  1.00  0.00
ATOM      5  NR  A   A   2       0.000   0.000  11.700  1.00  0.00
ATOM      6  NA  A   A   2       4.500   0.000   7.800  1.00  0.00
ATOM      7  NP  A   A   3       0.000   0.000   0.000  1.00  0.00
ATOM      8  NR  A   A   3       0.000   0.000   3.900  1.00  0.00
ATOM      9  NA  A   A   3       4.500   0.000   0.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    2    4
CONECT    4    5
CONECT    5    6
CONECT    5    7
CONECT    7    8
CONECT    8    9
TER
"""
        self.assertMultiLineEqual(expected_pdb, self.nucleicacid.to_pdb())

    def test_beads_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_beads = """ATOM      1  NP  A   A   1       0.000   0.000  15.600  1.00  0.00
ATOM      2  NR  A   A   1       0.000   0.000  19.500  1.00  0.00
ATOM      3  NA  A   A   1       4.500   0.000  15.600  1.00  0.00
ATOM      4  NP  A   A   2       0.000   0.000   7.800  1.00  0.00
ATOM      5  NR  A   A   2       0.000   0.000  11.700  1.00  0.00
ATOM      6  NA  A   A   2       4.500   0.000   7.800  1.00  0.00
ATOM      7  NP  A   A   3       0.000   0.000   0.000  1.00  0.00
ATOM      8  NR  A   A   3       0.000   0.000   3.900  1.00  0.00
ATOM      9  NA  A   A   3       4.500   0.000   0.000  1.00  0.00"""
        self.assertMultiLineEqual(expected_beads, self.nucleicacid.beads_to_pdb())

    def test_bonds_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """CONECT    1    2
CONECT    2    3
CONECT    2    4
CONECT    4    5
CONECT    5    6
CONECT    5    7
CONECT    7    8
CONECT    8    9"""
        self.assertMultiLineEqual(expected_bonds, self.nucleicacid.bonds_to_pdb())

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
1 	 NP 	 1 	 A 	 NP 	 1
2 	 NR 	 1 	 A 	 NR 	 2
3 	 NA 	 1 	 A 	 NA 	 3
4 	 NP 	 2 	 A 	 NP 	 4
5 	 NR 	 2 	 A 	 NR 	 5
6 	 NA 	 2 	 A 	 NA 	 6
7 	 NP 	 3 	 A 	 NP 	 7
8 	 NR 	 3 	 A 	 NR 	 8
9 	 NA 	 3 	 A 	 NA 	 9

[ bonds ]
; i  j funct   c0       c1
1 	 2 	 1 	 0.390 	 10000.000
2 	 3 	 1 	 0.586 	 10000.000
2 	 4 	 1 	 0.390 	 10000.000
4 	 5 	 1 	 0.390 	 10000.000
5 	 6 	 1 	 0.586 	 10000.000
5 	 7 	 1 	 0.390 	 10000.000
7 	 8 	 1 	 0.390 	 10000.000
8 	 9 	 1 	 0.586 	 10000.000
; Bonded Network to constrain system.
1 5 6 3.900000E-01 10000.000
4 8 6 3.900000E-01 10000.000

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
1 	 2 	 3 	 1 	 91.100 	 1000.000
1 	 2 	 4 	 1 	 113.100 	 1000.000
2 	 4 	 5 	 1 	 95.200 	 1000.000
3 	 2 	 4 	 1 	 100.800 	 1000.000
4 	 5 	 6 	 1 	 91.100 	 1000.000
4 	 5 	 7 	 1 	 113.100 	 1000.000
5 	 7 	 8 	 1 	 95.200 	 1000.000
6 	 5 	 7 	 1 	 100.800 	 1000.000
7 	 8 	 9 	 1 	 91.100 	 1000.000


[pairs]
; i j type V W
3    6    1    2.706510E+00    1.245558E+00
6    9    1    2.706510E+00    1.245558E+00

[exclusions]
;i j
3    6
6    9
"""
        self.assertMultiLineEqual(expected_itp, self.nucleicacid.to_itp("Nup49"))

    def test_monomers_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_monomers = """1 	 NP 	 1 	 A 	 NP 	 1
2 	 NR 	 1 	 A 	 NR 	 2
3 	 NA 	 1 	 A 	 NA 	 3
4 	 NP 	 2 	 A 	 NP 	 4
5 	 NR 	 2 	 A 	 NR 	 5
6 	 NA 	 2 	 A 	 NA 	 6
7 	 NP 	 3 	 A 	 NP 	 7
8 	 NR 	 3 	 A 	 NR 	 8
9 	 NA 	 3 	 A 	 NA 	 9"""
        self.assertMultiLineEqual(expected_monomers, self.nucleicacid.monomers_to_itp())

    def test_bonds_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_bonds = """1 	 2 	 1 	 0.390 	 10000.000
2 	 3 	 1 	 0.586 	 10000.000
2 	 4 	 1 	 0.390 	 10000.000
4 	 5 	 1 	 0.390 	 10000.000
5 	 6 	 1 	 0.586 	 10000.000
5 	 7 	 1 	 0.390 	 10000.000
7 	 8 	 1 	 0.390 	 10000.000
8 	 9 	 1 	 0.586 	 10000.000"""
        self.assertMultiLineEqual(expected_bonds, self.nucleicacid.bonds_to_itp())

    def test_angles_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_angles = """1 	 2 	 3 	 1 	 91.100 	 1000.000
1 	 2 	 4 	 1 	 113.100 	 1000.000
2 	 4 	 5 	 1 	 95.200 	 1000.000
3 	 2 	 4 	 1 	 100.800 	 1000.000
4 	 5 	 6 	 1 	 91.100 	 1000.000
4 	 5 	 7 	 1 	 113.100 	 1000.000
5 	 7 	 8 	 1 	 95.200 	 1000.000
6 	 5 	 7 	 1 	 100.800 	 1000.000
7 	 8 	 9 	 1 	 91.100 	 1000.000"""
        self.assertMultiLineEqual(expected_angles, self.nucleicacid.angles_to_itp())

    def test_base_stacking_to_itp(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        expected_nonbonded_params = """3    6    1    2.706510E+00    1.245558E+00
6    9    1    2.706510E+00    1.245558E+00"""
        self.assertMultiLineEqual(
            expected_nonbonded_params, self.nucleicacid.base_stacking_to_itp()
        )

    def test_base_stacking_exclusions_to_itp(self):
        """Test expected information generated.

        Returns
        -------
        None.

        """
        expected_nonbonded_params = """3    6
6    9"""
        self.assertMultiLineEqual(
            expected_nonbonded_params,
            self.nucleicacid.base_stacking_exclusions_to_itp(),
        )

    def test_to_ndx(self):
        """Test expected string produced.

        Returns
        -------
        None.

        """
        expected_ndx_dict = {
            "MOLECULE": ["1", "2", "3", "4", "5", "6", "7", "8", "9"],
            "CHAIN": ["1", "2", "4", "5", "7", "8"],
            "FYW": ["3", "6", "9"],
        }
        actual_ndx_dict = self.nucleicacid.to_ndx()
        self.assertDictEqual(expected_ndx_dict, actual_ndx_dict)

    def test_to_topology(self):
        """Test expected topology is produced.

        Returns
        -------
        None.

        """
        actual_topology = self.nucleicacid.to_topology()
        self.assertEqual(3, len(list(actual_topology.residues())))
        self.assertEqual(9, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(8, len(list(actual_topology.bonds())))

    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_serialisation = r"{'name': 'A3', 'potentials': {'BONDING': {'constants': {}, 'parameters': ['r'], 'potential_type': ('BONDED', 'ThreeBPNBondedPotential'), 'functional_form': 'kb(r-b0)^2'}, 'ANGULAR': {'constants': {'k_theta': Quantity(value=1000, unit=kilojoule/(mole*radian**2))}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'ThreeBPNAnglePotential'), 'functional_form': 'Harmonic'}, 'COULOMB': {'constants': {}, 'parameters': ['r'], 'potential_type': ('COULOMBIC', 'ThreebpnCoulombPotential'), 'functional_form': 'step(r - 0.3) *potential;\n    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);\nfactor = 4 * pi * permittivity;\neps_r = Ss'}, 'DISPERSION': {'constants': {}, 'parameters': ['r'], 'potential_type': ('DISPERSION', 'ThreebpnDispersionPotential'), 'functional_form': '4*epsilon*((sigma/r)^12-(sigma/r)^6);\nsigma=0.5*(sigma1+sigma2);\nepsilon=sqrt(epsilon1*epsilon2)'}}, 'monomers': {0: {'beads': {0: {'name': 'NP', 'position': array([ 0. ,  0. , 15.6]), 'mass': 100, 'charge': -1.0, 'id': 0, 'diameter': 0.6}, 1: {'name': 'NR', 'position': array([ 0. ,  0. , 19.5]), 'mass': 100, 'charge': 0.0, 'id': 1, 'diameter': 0.6}, 2: {'name': 'NA', 'position': array([ 4.5,  0. , 15.6]), 'mass': 100, 'charge': 0.0, 'id': 2, 'diameter': 0.6}}, 'monomer ID': 0, 'residue': 'A', 'chain_position': 0, 'internal_bonds': None}, 1: {'beads': {3: {'name': 'NP', 'position': array([0. , 0. , 7.8]), 'mass': 100, 'charge': -1.0, 'id': 3, 'diameter': 0.6}, 4: {'name': 'NR', 'position': array([ 0. ,  0. , 11.7]), 'mass': 100, 'charge': 0.0, 'id': 4, 'diameter': 0.6}, 5: {'name': 'NA', 'position': array([4.5, 0. , 7.8]), 'mass': 100, 'charge': 0.0, 'id': 5, 'diameter': 0.6}}, 'monomer ID': 1, 'residue': 'A', 'chain_position': 1, 'internal_bonds': None}, 2: {'beads': {6: {'name': 'NP', 'position': array([0., 0., 0.]), 'mass': 100, 'charge': -1.0, 'id': 6, 'diameter': 0.6}, 7: {'name': 'NR', 'position': array([0. , 0. , 3.9]), 'mass': 100, 'charge': 0.0, 'id': 7, 'diameter': 0.6}, 8: {'name': 'NA', 'position': array([4.5, 0. , 0. ]), 'mass': 100, 'charge': 0.0, 'id': 8, 'diameter': 0.6}}, 'monomer ID': 2, 'residue': 'A', 'chain_position': 2, 'internal_bonds': None}}, 'bonds': {0: [1], 1: [0, 2, 3], 2: [1], 3: [1, 4], 4: [3, 5, 6], 5: [4], 6: [4, 7], 7: [6, 8], 8: [7]}}"
        self.assertEqual(
            expected_serialisation, str(self.split_nb_nucleicacid.serialize())
        )
