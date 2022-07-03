# -*- coding: utf-8 -*-
"""
Script for running tests in environment.

:Authors:
    Mark Driver <mdd31>
"""

import unittest
import logging
import sys
from bpmsystemassembler.test.iotest.topcreatortest import TopCreatorTestCase
from bpmsystemassembler.test.singlemoleculetest.onbpaproteinassemblertest import (
    OnebpaProteinAssemblerTestCase,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


IO_TEST_CASES = [
    TopCreatorTestCase,
]


SINGLE_MOL_TEST_CASES = [
    OnebpaProteinAssemblerTestCase,
]


def create_test_suite():
    """Create Test suite for all unittests in module.

    Returns
    -------
    suite : unittest.TestSuite
        Test suite for all tests..

    """
    LOGGER.info("setting up loader and test suite")
    loader = unittest.TestLoader()
    suite = unittest.TestSuite()
    for test_case in IO_TEST_CASES:
        LOGGER.debug("Adding %s", test_case)
        suite.addTests(loader.loadTestsFromTestCase(test_case))
    for test_case in SINGLE_MOL_TEST_CASES:
        LOGGER.debug("Adding %s", test_case)
        suite.addTests(loader.loadTestsFromTestCase(test_case))
    return suite


def run_tests():
    """Run test suite. Exits if there is a failure.

    Returns
    -------
    None
    """
    LOGGER.info("calling test suite method")
    suite = create_test_suite()
    LOGGER.info("running test suite")
    ret = (
        not unittest.TextTestRunner(verbosity=2, stream=sys.stderr)
        .run(suite)
        .wasSuccessful()
    )
    if ret:
        sys.exit(ret)


if __name__ == "__main__":
    run_tests()
