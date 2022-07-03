# -*- coding: utf-8 -*-
"""
Script for running tests in environment.

:Authors:
    Mark Driver <mdd31>
"""

import unittest
import logging
import sys
from biomoleculemaker.test.iotest.proteinreadertest import ProteinReaderTestCase
from biomoleculemaker.test.iotest.biomoleculewritertest import BiomoleculeWriterTestCase
from biomoleculemaker.test.classestest.monomertest.onebpamonomertest import (
    OneBPAMonomerTestCase,
)
from biomoleculemaker.test.classestest.beadtest.particletest import ParticleTestCase
from biomoleculemaker.test.classestest.bondtest.bondmaptest import BondMapTestCase
from biomoleculemaker.test.classestest.polymertest.onebpaproteintest import (
    OnebpaProteinTestCase,
)
from biomoleculemaker.test.classestest.potentialtest.onebpaanglepotentialtest import (
    OnebpaAnglePotentialTestCase,
)
from biomoleculemaker.test.classestest.potentialtest.onebpadihedralpotentialtest import (
    OnebpaDihedralPotentialTestCase,
)
from biomoleculemaker.test.classestest.potentialtest.uniformharmonicbondpotentialtest import (
    UniformHarmonicBondPotentialTestCase,
)
from biomoleculemaker.test.generatorstest.coordinategeneratortest import (
    CoordinateGeneratorTestCase,
)
from biomoleculemaker.test.generatorstest.onebpaproteingeneratortest import (
    OneBpaProteinGeneratorTestCase,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


IO_TEST_CASES = [
    ProteinReaderTestCase,
    BiomoleculeWriterTestCase,
]

CLASSES_TEST_CASES = [
    OneBPAMonomerTestCase,
    ParticleTestCase,
    BondMapTestCase,
    OnebpaProteinTestCase,
    OnebpaAnglePotentialTestCase,
    OnebpaDihedralPotentialTestCase,
    UniformHarmonicBondPotentialTestCase,
]

GENERATORS_TEST_CASES = [
    CoordinateGeneratorTestCase,
    OneBpaProteinGeneratorTestCase,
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
    for test_case in CLASSES_TEST_CASES:
        LOGGER.debug("Adding %s", test_case)
        suite.addTests(loader.loadTestsFromTestCase(test_case))
    for test_case in GENERATORS_TEST_CASES:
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
