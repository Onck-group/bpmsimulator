# -*- coding: utf-8 -*-
"""
Script containing Periodboundary test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import copy
import numpy as np
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.bond.domainbondmap import DomainBondMap
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.domain.onebpadomain import (
    OnebpaDomain,
    DEFAULT_POTENTIALS,
)
from bpmsimulator.classes.molecule.onebpamultidomainprotein import OneBPAMultiDomainProtein
from bpmsimulator.classes.simulation.periodboundary import PeriodicBoundary, Vec3, Unit

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


class PeriodicBoundaryTestCase(unittest.TestCase):
    """PeriodicBoundary Test case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.monomers = {
            1: OnebpaMonomer("MET", [0.0, 0.0, 0.0], 1, 1),
            2: OnebpaMonomer("PHE", [3.800, 0.0, 0.0], 2, 2),
            3: OnebpaMonomer("GLY", [5.700, 3.291, 0.0], 3, 3),
            4: OnebpaMonomer("LEU", [3.800, 6.582, 0.0], 4, 4),
            5: OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 5, 5),
        }
        self.beads = {
            self.monomers[i].beads[0].id: self.monomers[i].beads[0]
            for i in self.monomers.keys()
        }
        self.domainbondmap = DomainBondMap({1: {2: {}}, 2: {3: {}}, 3: {4: {}}, 4: {5: {}}, 5: {}})
        self.bondmap = BondMap(domainmaps={"Nup49":self.domainbondmap}, domain_connections={})
        self.domain= OnebpaDomain(
            "Nup49", monomers=self.monomers, bondmap=self.bondmap
        )
        self.protein = OneBPAMultiDomainProtein(
            "Nup49",
            domains={self.domain.name: self.domain},
            bondmap=self.bondmap,
            potentials=copy.deepcopy(DEFAULT_POTENTIALS),
            )
        self.periodic_boundary = PeriodicBoundary(
            Vec3(16.582, 0.0, 0.0), Vec3(0.0, 16.582, 0.0), Vec3(0.0, 0.0, 16.582)
        )
        self.periodic_boundary2 = PeriodicBoundary(
            Vec3(13, 0.0, 0.0),
            Vec3(0.0, 13, 0.0),
            Vec3(0.0, 0.0, 13),
            unit=Unit.nanometer,
        )
        self.periodic_boundary3 = PeriodicBoundary(
            Vec3(250.0, 0.0, 0.0), Vec3(0.0, 250.0, 0.0), Vec3(0.0, 0.0, 250.0)
        )
        self.periodic_boundary4 = PeriodicBoundary(
            Vec3(10.6582, 0.0, 0.0),
            Vec3(0.0, 10.6582, 0.0),
            Vec3(0.0, 0.0, 10.6582),
            unit=Unit.nanometer,
        )
        self.periodic_boundary5 = PeriodicBoundary(
            Vec3(25.0, 0.0, 0.0), Vec3(0.0, 25.0, 0.0), Vec3(0.0, 0.0, 50.0)
        )
        self.periodic_boundary6 = PeriodicBoundary(
            Vec3(25.0, 0.0, 0.0), Vec3(0.0, 25.0, 0.0), Vec3(0.0, 0.0, 750.0)
        )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """

    def test_from_molecule(self):
        """Test expected periodic boundary conditions are returned.

        Returns
        -------
        None.

        """
        self.assertEqual(
            self.periodic_boundary, PeriodicBoundary.from_molecule(self.protein, 5.0)
        )

    def test_from_polymer_length(self):
        """Test expected periodic boundary conditions are returned.

        Returns
        -------
        None.

        """
        self.assertEqual(
            self.periodic_boundary2, PeriodicBoundary.from_polymer_length(5)
        )

    def test_from_specified_distance(self):
        """Test expected periodic boundary conditions are returned.

        Returns
        -------
        None.

        """
        self.assertEqual(
            self.periodic_boundary3, PeriodicBoundary.from_specified_distance(250.0)
        )

    def test_from_specified_distances(self):
        """Test expected periodic boundary conditions are returned.

        Returns
        -------
        None.

        """
        self.assertEqual(
            self.periodic_boundary3,
            PeriodicBoundary.from_specified_distances(250.0, 250.0, 250.0),
        )

    def test_from_bead_positions(self):
        """Test expected periodic boundary conditions are returned.

        Returns
        -------
        None.

        """
        LOGGER.info("protein: %s", self.protein.serialize())
        self.assertEqual(
            self.periodic_boundary4,
            PeriodicBoundary.from_bead_positions(
                self.protein.ordered_particle_positions, 50.0
            ),
        )


    def test_generate_extended_boundary(self):
        """Test expected periodic boundary conditions are returned.

        Returns
        -------
        None.

        """
        actual_boundary = self.periodic_boundary5.generate_extended_boundary(
            "x", "z", 30
        )
        self.assertEqual(self.periodic_boundary6, actual_boundary)

    def test_gromacs_box_vector(self):
        """Test expected periodic boundary conditions are returned.

        Returns
        -------
        None.

        """
        expected_array = np.array(
            [
                1.6582,
                1.6582,
                1.6582,
            ]
        )
        np.testing.assert_allclose(
            self.periodic_boundary.gromacs_box_vector(), expected_array
        )

    def test_enclosed_volume(self):
        """Test expected periodic boundary conditions are returned.

        Returns
        -------
        None.

        """
        expected_volume = 4.5594318893680015
        actual_volume = self.periodic_boundary.enclosed_volume()
        self.assertAlmostEqual(expected_volume, actual_volume)
