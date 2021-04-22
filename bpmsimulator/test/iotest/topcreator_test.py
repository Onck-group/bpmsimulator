# -*- coding: utf-8 -*-
"""
Script containing topcreator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.information.gromacsdefaults as gromacsdefaults
import bpmsimulator.io.topcreator as topcreator

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class TopCreatorTestCase(unittest.TestCase):
    """Top creator test case."""
    
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.details = {"defaults": gromacsdefaults.TOP_DEFAULTS,
                        "itpfiles": ["forcefield.itp", "Nup49.itp"],
                        "name": "Nup49",
                        "molecules": {"Nup49":1},
            }
    def test_create_top_contents(self):
        """Test expected contents written based on input arguments.

        Returns
        -------
        None.

        """
        expected_contents = """[ defaults ]
; nbfunc  comb-rule  gen-pairs	 fudgeLJ  fudgeQQ
    1        1           no	   1.0      1.0

#include "forcefield.itp"
#include "Nup49.itp"

[ system ]
; Name
Nup49

[ molecules ]
; Compound	#mols
Nup49    1
"""
        actual_contents = topcreator.create_top_contents(**self.details)
        self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_write_defaults(self):
        """Test expected contents written based on input arguments.

        Returns
        -------
        None.

        """
        expected_contents = """[ defaults ]
; nbfunc  comb-rule  gen-pairs	 fudgeLJ  fudgeQQ
    1        1           no	   1.0      1.0
"""
        actual_contents = topcreator.write_defaults(**self.details["defaults"])
        self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_write_itp_inclusions(self):
        """Test expected contents written based on input arguments.

        Returns
        -------
        None.

        """
        expected_contents = """#include "forcefield.itp"
#include "Nup49.itp"
"""
        actual_contents = topcreator.write_itp_inclusions(*self.details["itpfiles"])
        self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_write_system_information(self):
        """Test expected contents written based on input arguments.

        Returns
        -------
        None.

        """
        expected_inf = """[ system ]
; Name
Nup49
"""
        self.assertMultiLineEqual(expected_inf, topcreator.write_system_information("Nup49"))
    def test_write_molecules(self):
        """Test expected contents written based on input arguments.

        Returns
        -------
        None.

        """
        expected_molecules = """[ molecules ]
; Compound	#mols
Nup49    1
"""
        actual_molecules = topcreator.write_molecules(**self.details["molecules"])
        self.assertMultiLineEqual(expected_molecules, actual_molecules)