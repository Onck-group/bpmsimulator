# -*- coding: utf-8 -*-
"""
Script containing Glycoprotein generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import networkx as nx
import bpmsimulator.generators.glycoproteingenerator as glycogen
# from bpmsimulator.classes.molecule.onebpamultidomaincationpiprotein import OneBPAMultiDomainProtein, OneBPAMultiDomainCationPiProtein
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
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


class OneBpaProteinGeneratorTestCase(unittest.TestCase):
    """OneBpaProteinGenerator Test Case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_cg_glycoprotein = (
            (parent_directory / "resources/examplecgglycoprotein.pdb")
            .absolute()
            .as_posix()
        )
        self.cg_protein_json = {
            "pdb_contents": self.read_file(self.example_cg_glycoprotein),
            "domain_data": {"IDR":{"start":1, "end":5,
                                "segid":"A",
                                "domain_type":"protein"},
                         "SACCHARIDE":{"start":6, "end":10,
                                             "segid":"A",
                                             "domain_type":"saccharide"}},
            "domain_connections": {("IDR", "SACCHARIDE"):[4,5]}, #needs to use python indexing
            "mol_name": "chimera",
            "mol_type": "glycoprotein",
            "pdb_type": "CG",
            
            }
        self.expected_itp_cg = (
            (parent_directory / "resources/onebps/glycoprotein_1bpa.itp")
            .absolute()
            .as_posix()
        )
        self.expected_pdb_cg = (
            (parent_directory / "resources/onebps/glycoprotein_1bpa.pdb")
            .absolute()
            .as_posix()
        )
    def read_file(self, filename):
        ""
        with open(filename, "r") as filein:
            contents = filein.read()
            return contents
        
    def test_(self):
        """Test expected infomration is returned.
        

        Returns
        -------
        None.

        """
        self.fail("not implemented.")