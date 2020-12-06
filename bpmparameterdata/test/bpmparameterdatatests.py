# -*- coding: utf-8 -*-
"""
Script for running tests in environment.

:Authors:
    Mark Driver <mdd31>
"""

import unittest
import logging
import sys
from bpmparameterdata.test.informationtest import InformationTestCase
from bpmparameterdata.test.onebpadatatest import OneBPATestCase


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

INFORMATION_TEST_CASES = [
    InformationTestCase,
    OneBPATestCase,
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
    for test_case in INFORMATION_TEST_CASES:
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