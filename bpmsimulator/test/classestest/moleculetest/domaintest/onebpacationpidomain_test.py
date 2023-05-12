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
from bpmsimulator.classes.molecule.domain.onebpacationpidomain import OnebpaCationPiDomain
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import (
    OnebpaAnglePotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import (
    OnebpaDihedralPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import (
    OnebpaCoulombPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import (
    OnebpaDispersionPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpacationpitpotential import (
    OnebpaCationPiPotential,
)

import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class OnebpaDomainTestCase(unittest.TestCase):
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
        self.bondmap = DomainBondMap({0: {1: {}}, 1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {}})
        self.potentials = {
            "BONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
            "ANGULAR": OnebpaAnglePotential(),
            "DIHEDRAL": OnebpaDihedralPotential(),
            "COULOMB": OnebpaCoulombPotential(150.0, 300.0),
            "DISPERSION": OnebpaDispersionPotential(),
            "CATIONPI": OnebpaCationPiPotential(),
        }
        self.rotation_matrix = geometryutils.generate_rotation_matrix_degrees(
            np.array([0, 0, 1]), 180
        )
        self.protein = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.translated_protein = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.translated_monomers,
            bondmap=self.bondmap,
            potentials=copy.deepcopy(self.potentials),
        )
        self.rotated_protein = OnebpaCationPiDomain(
            "Nup49",
            monomers=self.rotated_monomers,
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

    def test_openmm_topology_chain(self):
        """Test expected topolgy is produced.

        Returns
        -------
        None.

        """
        actual_topology, actual_chain = self.protein.openmm_topology_chain
        self.assertEqual(5, len(list(actual_topology.residues())))
        self.assertEqual(5, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(5, len(list(actual_chain.residues())))
        self.assertEqual(5, len(list(actual_chain.atoms())))
        self.assertEqual(4, len(list(actual_topology.bonds())))

    def test_update_potentials(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """
        self.assertEqual(
            4, self.protein.potentials["BONDING"].openmm_potential.getNumBonds()
        )
        self.assertEqual(
            3, self.protein.potentials["ANGULAR"].openmm_potential.getNumBonds()
        )
        self.assertEqual(
            2, self.protein.potentials["DIHEDRAL"].openmm_potential.getNumBonds()
        )
        self.assertEqual(
            5, self.protein.potentials["DISPERSION"].openmm_potential.getNumParticles()
        )
        self.assertEqual(
            5, self.protein.potentials["COULOMB"].openmm_potential.getNumParticles()
        )

    def test__update_angle_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """

        self.assertEqual(
            3, self.protein.potentials["ANGULAR"].openmm_potential.getNumBonds()
        )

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
                self.protein.potentials["BONDING"].openmm_potential
            ),
        )

        self.assertEqual(
            4, self.protein.potentials["BONDING"].openmm_potential.getNumBonds()
        )

    def test__update_dihedral_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """

        self.assertEqual(
            2, self.protein.potentials["DIHEDRAL"].openmm_potential.getNumBonds()
        )

    def test__update_coulomb_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """

        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="5" energy="step(r - 0.3) *potential;&#x0A;    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;&#x0A;exponential = exp(r/z) " forceGroup="4" method="2" name="CustomNonbondedForce" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="charge"/>
	</PerParticleParameters>
	<GlobalParameters>
		<Parameter default="1.2732761593863513" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169688e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
		<Parameter default=".25" name="z"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1="0"/>
		<Particle param1="0"/>
		<Particle param1="0"/>
		<Particle param1="0"/>
		<Particle param1="1"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="0" p2="1"/>
		<Exclusion p1="1" p2="2"/>
		<Exclusion p1="2" p2="3"/>
		<Exclusion p1="3" p2="4"/>
		<Exclusion p1="0" p2="2"/>
		<Exclusion p1="1" p2="3"/>
		<Exclusion p1="2" p2="4"/>
		<Exclusion p1="0" p2="3"/>
		<Exclusion p1="1" p2="4"/>
		<Exclusion p1="4" p2="0"/>
	</Exclusions>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        LOGGER.info(
            "Potential XML: %s",
            mm.XmlSerializer.serialize(
                self.protein.potentials["COULOMB"].openmm_potential
            ),
        )
        self.assertEqual(
            5, self.protein.potentials["COULOMB"].openmm_potential.getNumParticles()
        )
        self.assertEqual(
            10, self.protein.potentials["COULOMB"].openmm_potential.getNumExclusions()
        )
        self.assertMultiLineEqual(
            expected_xml,
            mm.XmlSerializer.serialize(
                self.protein.potentials["COULOMB"].openmm_potential
            ),
        )

    def test__update_dispersion_potential(self):
        """Test potentials have been updated.

        Returns
        -------
        None.

        """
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
	<Particles>
		<Particle param1="1"/>
		<Particle param1=".78"/>
		<Particle param1=".45"/>
		<Particle param1="1"/>
		<Particle param1=".01"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="0" p2="1"/>
		<Exclusion p1="1" p2="2"/>
		<Exclusion p1="2" p2="3"/>
		<Exclusion p1="3" p2="4"/>
		<Exclusion p1="0" p2="2"/>
		<Exclusion p1="1" p2="3"/>
		<Exclusion p1="2" p2="4"/>
		<Exclusion p1="0" p2="3"/>
		<Exclusion p1="1" p2="4"/>
		<Exclusion p1="4" p2="0"/>
	</Exclusions>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        self.assertEqual(
            5, self.protein.potentials["DISPERSION"].openmm_potential.getNumParticles()
        )
        self.assertEqual(
            10,
            self.protein.potentials["DISPERSION"].openmm_potential.getNumExclusions(),
        )
        self.assertMultiLineEqual(
            expected_xml,
            mm.XmlSerializer.serialize(
                self.protein.potentials["DISPERSION"].openmm_potential
            ),
        )

    def test__update_cationpi_potential(self):
        """Test potentials have been updated.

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
	<Particles>
		<Particle param1="0"/>
		<Particle param1="2"/>
	</Particles>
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
        self.assertEqual(
            2, self.protein.potentials["CATIONPI"].openmm_potential.getNumParticles()
        )
        self.assertEqual(
            0, self.protein.potentials["CATIONPI"].openmm_potential.getNumExclusions()
        )
        self.assertMultiLineEqual(
            expected_xml,
            mm.XmlSerializer.serialize(
                self.protein.potentials["CATIONPI"].openmm_potential
            ),
        )

    def test_openmm_chain_positions(self):
        """Test expected positions are returned.

        Returns
        -------
        None.

        """
        expected_positions = [
            unit.Quantity(value=Vec3(x=0.0, y=0.0, z=0.0), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=3.8, y=0.0, z=0.0), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=5.7, y=3.291, z=0.0), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=3.8, y=6.582, z=0.0), unit=unit.angstrom),
            unit.Quantity(value=Vec3(x=0.0, y=6.582, z=0.0), unit=unit.angstrom),
        ]
        self.assertListEqual(expected_positions, self.protein.openmm_chain_positions)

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
            chain_id=1,
            potentials=copy.deepcopy(self.potentials),
        )

        actual_topology, actual_chain = protein_copy.openmm_topology_chain
        self.assertEqual(5, len(list(actual_topology.residues())))
        self.assertEqual(5, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(5, len(list(actual_chain.residues())))
        self.assertEqual(5, len(list(actual_chain.atoms())))
        self.assertEqual(4, len(list(actual_topology.bonds())))

    def test_to_pdb(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_pdb = """ATOM      1  F   PHE     1       0.000   0.000   0.000  1.00  0.00
ATOM      2  M   MET     2       3.800   0.000   0.000  1.00  0.00
ATOM      3  G   GLY     3       5.700   3.291   0.000  1.00  0.00
ATOM      4  L   LEU     4       3.800   6.582   0.000  1.00  0.00
ATOM      5  K   LYS     5       0.000   6.582   0.000  1.00  0.00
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
        expected_beads = """ATOM      1  F   PHE     1       0.000   0.000   0.000  1.00  0.00
ATOM      2  M   MET     2       3.800   0.000   0.000  1.00  0.00
ATOM      3  G   GLY     3       5.700   3.291   0.000  1.00  0.00
ATOM      4  L   LEU     4       3.800   6.582   0.000  1.00  0.00
ATOM      5  K   LYS     5       0.000   6.582   0.000  1.00  0.00"""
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
        expected_angles = """1 	 2 	 3 	 8 	 3 	 1
2 	 3 	 4 	 8 	 1 	 1
3 	 4 	 5 	 8 	 3 	 1"""
        self.assertMultiLineEqual(expected_angles, self.protein.angles_to_itp())

    def test_dihedrals_to_itp(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        expected_dihedrals = """1 	 2 	 3 	 4 	 8 	 31 	 1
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

    def test_to_topology(self):
        """Test expected topology is produced.


        Returns
        -------
        None.

        """
        actual_topology = self.protein.to_topology()
        self.assertEqual(5, len(list(actual_topology.residues())))
        self.assertEqual(5, len(list(actual_topology.atoms())))
        self.assertEqual(1, len(list(actual_topology.chains())))
        self.assertEqual(4, len(list(actual_topology.bonds())))

    def test_serialize(self):
        """Test expected information was stored.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        expected_dict = {
            "bonds": {1: [2], 2: [3], 3: [4], 4: [5], 5: []},
            "monomers": {
                1: {
                    "beads": {
                        1: {
                            "charge": 0,
                            "id": 1,
                            "mass": 124,
                            "name": "MET",
                            "position": np.array([0.0, 0.0, 0.0]),
                            "diameter": 0.6,
                        }
                    },
                    "chain_position": 1,
                    "internal_bonds": None,
                    "monomer ID": 1,
                    "residue": "MET",
                },
                2: {
                    "beads": {
                        2: {
                            "charge": 0,
                            "id": 2,
                            "mass": 124,
                            "name": "PHE",
                            "position": np.array([3.8, 0.0, 0.0]),
                            "diameter": 0.6,
                        }
                    },
                    "chain_position": 2,
                    "internal_bonds": None,
                    "monomer ID": 2,
                    "residue": "PHE",
                },
                3: {
                    "beads": {
                        3: {
                            "charge": 0,
                            "id": 3,
                            "mass": 124,
                            "name": "GLY",
                            "position": np.array([5.7, 3.291, 0.0]),
                            "diameter": 0.6,
                        }
                    },
                    "chain_position": 3,
                    "internal_bonds": None,
                    "monomer ID": 3,
                    "residue": "GLY",
                },
                4: {
                    "beads": {
                        4: {
                            "charge": 0,
                            "id": 4,
                            "mass": 124,
                            "name": "LEU",
                            "position": np.array([3.8, 6.582, 0.0]),
                            "diameter": 0.6,
                        }
                    },
                    "chain_position": 4,
                    "internal_bonds": None,
                    "monomer ID": 4,
                    "residue": "LEU",
                },
                5: {
                    "beads": {
                        5: {
                            "charge": 0,
                            "id": 5,
                            "mass": 124,
                            "name": "ASN",
                            "position": np.array([0.0, 6.582, 0.0]),
                            "diameter": 0.6,
                        }
                    },
                    "chain_position": 5,
                    "internal_bonds": None,
                    "monomer ID": 5,
                    "residue": "ASN",
                },
            },
            "potentials": {
                "ANGULAR": {
                    "constants": {},
                    "functional_form": "tabulated",
                    "parameters": ["theta"],
                    "potential_type": ("ANGULAR", "OnebpaAnglePotential"),
                },
                "BONDING": {
                    "constants": {"b0": 0.38, "kb": 8038},
                    "functional_form": "kb(r-b0)^2",
                    "parameters": ["r"],
                    "potential_type": ("BONDED", "UniformHarmonicBondPotential"),
                },
                "DIHEDRAL": {
                    "constants": {},
                    "functional_form": "tabulated",
                    "parameters": ["phi"],
                    "potential_type": ("DIHEDRAL", "OnebpaDihedralPotential"),
                },
            },
        }
        expected_str = r"{'name': 'Nup49', 'potentials': {'BONDING': {'constants': {'kb': Quantity(value=8038, unit=kilojoule/(nanometer**2*mole)), 'b0': Quantity(value=0.38, unit=nanometer)}, 'parameters': ['r'], 'potential_type': ('BONDED', 'UniformHarmonicBondPotential'), 'functional_form': 'kb(r-b0)^2'}, 'ANGULAR': {'constants': {}, 'parameters': ['theta'], 'potential_type': ('ANGULAR', 'OnebpaAnglePotential'), 'functional_form': 'tabulated'}, 'DIHEDRAL': {'constants': {}, 'parameters': ['phi'], 'potential_type': ('DIHEDRAL', 'OnebpaDihedralPotential'), 'functional_form': 'tabulated'}, 'COULOMB': {'constants': {}, 'parameters': ['r'], 'potential_type': ('COULOMBIC', 'OnebpaCoulombPotential'), 'functional_form': 'step(r - 0.3) *potential;\n    potential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);\nfactor = 4 * pi * permittivity;\neps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;\nexponential = exp(r/z) '}, 'DISPERSION': {'constants': {}, 'parameters': ['r'], 'potential_type': ('DISPERSION', 'OnebpaDispersionPotential'), 'functional_form': 'linpot + innerpot + outpot;\nlinpot = step(0.3-r)*(linepsdep + linepsrep);\nlinepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );\nlinepsrep = epsrep *(hterm + (0.3-r)* dhterm);\ninnerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);\ninnerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);\ninnerepsrep = epsrep *(sigma / r)^8;\noutpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; \nepsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;\n'}, 'CATIONPI': {'constants': {}, 'parameters': ['r', 'epsilon_cp'], 'potential_type': ('DISPERSION', 'OnebpaCationPiPotential'), 'functional_form': 'epsilon * (linpot + outpot);\nlinpot = step(0.3-r)*(linepsdep + linepsrep);\nlinepsdep = ( gterm + (0.3 -r)* dgterm );\nlinepsrep = (hterm + (0.3-r)* dhterm);\noutpot = step(r-0.3) * (3*(sigma / r)^8 -4 * (sigma / r)^6);\nepsilon = epscatpimap(epscat1, epscat2);\n'}}, 'monomers': {0: {'beads': {0: {'name': 'PHE', 'position': array([0., 0., 0.]), 'mass': 124, 'charge': 0, 'id': 0, 'diameter': 0.6}}, 'monomer ID': 0, 'residue': 'PHE', 'chain_position': 1, 'internal_bonds': None}, 1: {'beads': {1: {'name': 'MET', 'position': array([3.8, 0. , 0. ]), 'mass': 124, 'charge': 0, 'id': 1, 'diameter': 0.6}}, 'monomer ID': 1, 'residue': 'MET', 'chain_position': 2, 'internal_bonds': None}, 2: {'beads': {2: {'name': 'GLY', 'position': array([5.7  , 3.291, 0.   ]), 'mass': 124, 'charge': 0, 'id': 2, 'diameter': 0.6}}, 'monomer ID': 2, 'residue': 'GLY', 'chain_position': 3, 'internal_bonds': None}, 3: {'beads': {3: {'name': 'LEU', 'position': array([3.8  , 6.582, 0.   ]), 'mass': 124, 'charge': 0, 'id': 3, 'diameter': 0.6}}, 'monomer ID': 3, 'residue': 'LEU', 'chain_position': 4, 'internal_bonds': None}, 4: {'beads': {4: {'name': 'LYS', 'position': array([0.   , 6.582, 0.   ]), 'mass': 124, 'charge': 1, 'id': 4, 'diameter': 0.6}}, 'monomer ID': 4, 'residue': 'LYS', 'chain_position': 5, 'internal_bonds': None}}, 'bonds': {0: [1], 1: [0, 2], 2: [1, 3], 3: [2, 4], 4: [3]}}"
        actual_dict = self.protein.serialize()
        self.assertMultiLineEqual(expected_str, str(actual_dict))
