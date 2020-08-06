# -*- coding: utf-8 -*-
"""
Script for information tests.

@author: mark
"""

import logging
import sys
import pathlib
import unittest
import bpmparameterdata.information as bpminf

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class InformationTestCase(unittest.TestCase):
    """Test Case to check information consistency."""
    
    def test_AA_LIB(self):
        """Test properties of AA_LIB.

        Returns
        -------
        None.

        """
        self.assertEqual(20, len(bpminf.AA_LIB))
        self.assertEqual("C", bpminf.AA_LIB["CYS"])
    def test_res_lib(self):
        """Test properties of RES_LIB.

        Returns
        -------
        None.

        """
        self.assertEqual(20, len(bpminf.RES_LIB))
        self.assertEqual("CYS", bpminf.RES_LIB["C"])
        