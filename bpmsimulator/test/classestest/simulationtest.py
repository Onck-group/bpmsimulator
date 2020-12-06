# -*- coding: utf-8 -*-
"""
Script containing SingleMoleculeSystem test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import copy
import numpy as np
from simtk.unit import Quantity, nanometer
from bpmsystemassembler.classes.system.singlemoleculesystem import SingleMoleculeSystem


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class SimulationTestCase(unittest.TestCase):
    """SingleMoleculeSystem Test case"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
    @unittest.skip("blank test")
    def test_system(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("blank test")
    def test_integrator(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("blank test")
    def test_openmmsystem(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("blank test")
    def test_openmm_simulation(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("blank test")
    def test_minimise(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("blank test")
    def test_add_reporter(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("blank test")
    def test_set_velocities(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("blank test")
    def test_equilibrate_simulation(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")
    @unittest.skip("blank test")
    def test_run_production(self):
        """Test expected information is stored.

        Returns
        -------
        None.

        """
        self.fail("not implemented.")