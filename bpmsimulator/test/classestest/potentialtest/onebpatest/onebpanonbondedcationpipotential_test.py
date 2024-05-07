# -*- coding: utf-8 -*-
"""
Script containing OnebpaNonbondedPotential class test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import simtk.openmm as mm
from bpmsimulator.classes.potential.onebpa.onebpanonbondedcationpipotential import (
    OnebpaNonbondedCationPiPotential,
)
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.classes.bead.particle import Particle

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpanonbondedPotentialTestCase(unittest.TestCase):
    """"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[3]
        self.example_file = (
            (parent_directory / "resources/onebpa/onebpaforcefield.itp")
            .absolute()
            .as_posix()
        )
        self.expected_file = (
            (parent_directory / "resources/onebpa/onebpanonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.expected_catpi_file = (
            (parent_directory / "resources/onebpa/onebpacatpinonbonded.xvg")
            .absolute()
            .as_posix()
        )
        self.actual_filename = "nonbondedtable.xvg"
        self.cat_pi_filename = "nonbondedtable_RK_FYW.xvg"
        self.potential = OnebpaNonbondedCationPiPotential(150, 300)
        self.particle1 = Particle(
            "LYS",
            1,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle2 = Particle(
            "LYS",
            2,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle3 = Particle(
            "LYS",
            3,
            charge=onebpadata.DEFAULT_CHARGE["K"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["K"],
        )
        self.particle4 = Particle(
            "PRO",
            4,
            charge=onebpadata.DEFAULT_CHARGE["P"],
            hydrophobicity=onebpadata.DEFAULT_HP_dict["P"],
        )

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_filename):
            os.remove(self.actual_filename)
        if os.path.isfile(self.cat_pi_filename):
            os.remove(self.cat_pi_filename)

    def test_repr(self):
        """test expected value is returned.

        Returns
        -------
        None.

        """
        expected_value = """potential.onebpa.OnebpaNonbondedCationPiPotential(150, 300,
    hydrophobicities={'A': 0.7, 'R': 0.01, 'N': 0.28, 'D': 0.005, 'C': 0.68, 'Q': 0.4, 'E': 0.005, 'G': 0.45, 'H': 0.56, 'I': 0.98, 'L': 1.0, 'K': 0.01, 'M': 0.78, 'F': 0.8, 'P': 0.67, 'S': 0.42, 'T': 0.43, 'W': 0.8, 'Y': 0.55, 'V': 0.94, 'FA': 0.06492594907429178, 'FR': 0.0009275135582041683, 'FN': 0.025970379629716715, 'FD': 0.0004637567791020841, 'FC': 0.06307092195788344, 'FQ': 0.03710054232816673, 'FE': 0.0004637567791020841, 'FG': 0.04173811011918757, 'FH': 0.05194075925943343, 'FI': 0.09089632870400849, 'FL': 0.09275135582041683, 'FK': 0.0009275135582041683, 'FM': 0.07234605753992512, 'FF': 0.07420108465633346, 'FP': 0.06214340839967928, 'FS': 0.03895556944457507, 'FT': 0.039883083002779235, 'FW': 0.07420108465633346, 'FY': 0.05101324570122926, 'FV': 0.08718627447119182},
    charges={'A': 0, 'R': 1, 'N': 0, 'D': -1, 'C': 0, 'Q': 0, 'E': -1, 'G': 0, 'H': 0, 'I': 0, 'L': 0, 'K': 1, 'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0, 'FA': 0, 'FR': 1, 'FN': 0, 'FD': -1, 'FC': 0, 'FQ': 0, 'FE': -1, 'FG': 0, 'FH': 0, 'FI': 0, 'FL': 0, 'FK': 1, 'FM': 0, 'FF': 0, 'FP': 0, 'FS': 0, 'FT': 0, 'FW': 0, 'FY': 0, 'FV': 0},
    repulsions={'C': 5.0, 'D': 5.0, 'S': 5.0, 'Q': 5.0, 'K': 5.0, 'I': 5.0, 'P': 5.0, 'T': 5.0, 'F': 5.0, 'N': 5.0, 'G': 5.0, 'H': 5.0, 'L': 5.0, 'R': 5.0, 'W': 5.0, 'A': 5.0, 'V': 5.0, 'E': 5.0, 'Y': 5.0, 'M': 5.0, 'FC': 3.5, 'FD': 3.5, 'FS': 3.5, 'FQ': 3.5, 'FK': 3.5, 'FI': 3.5, 'FP': 3.5, 'FT': 3.5, 'FF': 3.5, 'FN': 3.5, 'FG': 3.5, 'FH': 3.5, 'FL': 3.5, 'FR': 3.5, 'FW': 3.5, 'FA': 3.5, 'FV': 3.5, 'FE': 3.5, 'FY': 3.5, 'FM': 3.5},
    alpha=0.15,
    hydrophobic_strength=6.5,
    electrostatic_pairs=False,
    electrostatic_interactions={'RR': {'C6': 5.0, 'C12': 5.0}, 'RK': {'C6': 5.0, 'C12': 5.0}, 'RD': {'C6': 5.0, 'C12': 5.0}, 'RE': {'C6': 5.0, 'C12': 5.0}, 'RFR': {'C6': 5.0, 'C12': 5.0}, 'RFK': {'C6': 5.0, 'C12': 5.0}, 'RFD': {'C6': 5.0, 'C12': 5.0}, 'RFE': {'C6': 5.0, 'C12': 5.0}, 'KK': {'C6': 5.0, 'C12': 5.0}, 'KD': {'C6': 5.0, 'C12': 5.0}, 'KE': {'C6': 5.0, 'C12': 5.0}, 'KFR': {'C6': 5.0, 'C12': 5.0}, 'KFK': {'C6': 5.0, 'C12': 5.0}, 'KFD': {'C6': 5.0, 'C12': 5.0}, 'KFE': {'C6': 5.0, 'C12': 5.0}, 'DD': {'C6': 5.0, 'C12': 5.0}, 'DE': {'C6': 5.0, 'C12': 5.0}, 'DFR': {'C6': 5.0, 'C12': 5.0}, 'DFK': {'C6': 5.0, 'C12': 5.0}, 'DFD': {'C6': 5.0, 'C12': 5.0}, 'DFE': {'C6': 5.0, 'C12': 5.0}, 'EE': {'C6': 5.0, 'C12': 5.0}, 'EFR': {'C6': 5.0, 'C12': 5.0}, 'EFK': {'C6': 5.0, 'C12': 5.0}, 'EFD': {'C6': 5.0, 'C12': 5.0}, 'EFE': {'C6': 5.0, 'C12': 5.0}, 'FRFR': {'C6': 5.0, 'C12': 5.0}, 'FRFK': {'C6': 5.0, 'C12': 5.0}, 'FRFD': {'C6': 5.0, 'C12': 5.0}, 'FRFE': {'C6': 5.0, 'C12': 5.0}, 'FKFK': {'C6': 5.0, 'C12': 5.0}, 'FKFD': {'C6': 5.0, 'C12': 5.0}, 'FKFE': {'C6': 5.0, 'C12': 5.0}, 'FDFD': {'C6': 5.0, 'C12': 5.0}, 'FDFE': {'C6': 5.0, 'C12': 5.0}, 'FEFE': {'C6': 5.0, 'C12': 5.0}},
    nonbonded_pairs=False,
    nonbonded_interactions={'RG': {'C6': 5, 'C12': 5}, 'KG': {'C6': 5, 'C12': 5}, 'DG': {'C6': 5, 'C12': 5}, 'EG': {'C6': 5, 'C12': 5}, 'RS': {'C6': 5, 'C12': 5}, 'KS': {'C6': 5, 'C12': 5}, 'DS': {'C6': 5, 'C12': 5}, 'ES': {'C6': 5, 'C12': 5}, 'RQ': {'C6': 5, 'C12': 5}, 'KQ': {'C6': 5, 'C12': 5}, 'DQ': {'C6': 5, 'C12': 5}, 'EQ': {'C6': 5, 'C12': 5}, 'FF': {'C6': 7.5, 'C12': 5}, 'FY': {'C6': 7.745966692414834, 'C12': 5}, 'FW': {'C6': 7.984359711335656, 'C12': 5}, 'FH': {'C6': 6.98212002188447, 'C12': 5}, 'FFF': {'C6': 7.5, 'C12': 5}, 'FFY': {'C6': 7.745966692414834, 'C12': 5}, 'FFW': {'C6': 7.984359711335656, 'C12': 5}, 'FFH': {'C6': 6.98212002188447, 'C12': 5}, 'YY': {'C6': 8.0, 'C12': 5}, 'YW': {'C6': 8.246211251235321, 'C12': 5}, 'YH': {'C6': 7.211102550927978, 'C12': 5}, 'YFF': {'C6': 7.745966692414834, 'C12': 5}, 'YFY': {'C6': 8.0, 'C12': 5}, 'YFW': {'C6': 8.246211251235321, 'C12': 5}, 'YFH': {'C6': 7.211102550927978, 'C12': 5}, 'WW': {'C6': 8.5, 'C12': 5}, 'WH': {'C6': 7.433034373659253, 'C12': 5}, 'WFF': {'C6': 7.984359711335656, 'C12': 5}, 'WFY': {'C6': 8.246211251235321, 'C12': 5}, 'WFW': {'C6': 8.5, 'C12': 5}, 'WFH': {'C6': 7.433034373659253, 'C12': 5}, 'HH': {'C6': 6.5, 'C12': 5}, 'HFF': {'C6': 6.98212002188447, 'C12': 5}, 'HFY': {'C6': 7.211102550927978, 'C12': 5}, 'HFW': {'C6': 7.433034373659253, 'C12': 5}, 'HFH': {'C6': 6.5, 'C12': 5}, 'FFFF': {'C6': 7.5, 'C12': 5}, 'FFFY': {'C6': 7.745966692414834, 'C12': 5}, 'FFFW': {'C6': 7.984359711335656, 'C12': 5}, 'FFFH': {'C6': 6.98212002188447, 'C12': 5}, 'FYFY': {'C6': 8.0, 'C12': 5}, 'FYFW': {'C6': 8.246211251235321, 'C12': 5}, 'FYFH': {'C6': 7.211102550927978, 'C12': 5}, 'FWFW': {'C6': 8.5, 'C12': 5}, 'FWFH': {'C6': 7.433034373659253, 'C12': 5}, 'FHFH': {'C6': 6.5, 'C12': 5}},
    catpi={'RF': 6.3, 'RY': 7.0, 'RW': 8.7, 'KF': 3.79, 'KY': 5.13, 'KW': 6.26, 'FRF': 6.3, 'FRY': 7.0, 'FRW': 8.7, 'FKF': 3.79, 'FKY': 5.13, 'FKW': 6.26, 'RFF': 6.3, 'RFY': 7.0, 'RFW': 8.7, 'KFF': 3.79, 'KFY': 5.13, 'KFW': 6.26, 'FRFF': 6.3, 'FRFY': 7.0, 'FRFW': 8.7, 'FKFF': 3.79, 'FKFY': 5.13, 'FKFW': 6.26},
    r_catpi=0.6)"""
        actual_value = repr(self.potential)
        self.assertEqual(expected_value, actual_value)

    def test_potential_type(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_value = ("NONBONDED", "OnebpaNonbondedCationPiPotential")
        self.assertEqual(expected_value, self.potential.potential_type)

    def test_constants(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_constants = {}
        self.assertDictEqual(expected_constants, self.potential.constants)

    def test_functional_form(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        expected_form = """"""
        self.assertMultiLineEqual(expected_form, self.potential.functional_form)

    def test_parameters(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        self.assertListEqual(["r"], self.potential.parameters)

    @unittest.skip("Not implemented openmm interface")
    def test_openmm_potential(self):
        """Test expected potential is set.

        Returns
        -------
        None.

        """
        self.assertTrue(self.potential.openmm_potential is not None)

    @unittest.skip("Not implemented openmm interface")
    def test_add_force(self):
        """Test expected force is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.particle1)
        self.potential.add_force(self.particle4)
        self.assertListEqual(
            [0.005, 1.0], list(self.potential.openmm_potential.getParticleParameters(0))
        )
        self.assertListEqual(
            [0.65, 0.0], list(self.potential.openmm_potential.getParticleParameters(1))
        )

    @unittest.skip("Not implemented openmm interface")
    def test_add_exclusion(self):
        """Test expected exclusion is added.

        Returns
        -------
        None.

        """
        self.potential.add_force(self.particle1)
        self.potential.add_force(self.particle2)
        self.potential.add_force(self.particle3)
        self.potential.add_force(self.particle4)
        self.potential.add_exclusion(self.particle1, self.particle2)
        self.potential.add_exclusion(self.particle2, self.particle3)
        self.potential.add_exclusion(self.particle3, self.particle4)
        expected_xml = """<?xml version="1.0" ?>
<Force cutoff="5" energy="step(2.5-r)* dispersion + coulombic;&#x0A;dispersion = linpot + innerpot + outpot;&#x0A;linpot = step(0.3-r)*(linepsdep + linepsrep);&#x0A;linepsdep = epsilon * ( gterm + (0.3 -r)* dgterm );&#x0A;linepsrep = epsrep *(hterm + (0.3-r)* dhterm);&#x0A;innerpot = step(sigma - r) * step(r-0.3) * (innerepsdep + innerepsrep);&#x0A;innerepsdep = epsilon * (-4.0/3.0 * (sigma / r)^6 + 1.0/3.0);&#x0A;innerepsrep = epsrep *(sigma / r)^8;&#x0A;outpot = step(r-sigma) * (epsrep - epsilon)* (sigma/ r)^8; &#x0A;epsilon = epsHP * ((epsi1 * epsi2)^alpha)^0.5;&#x0A;coulombic = step(r - 0.3) *cpotential;&#x0A;cpotential = ((charge1 * charge2 * unitfactor)/ (factor * eps_r * r))*exp(-kappa *r);&#x0A;factor = 4 * pi * permittivity;&#x0A;eps_r = Ss * (1 - ((r/z)^2 * (exponential)/(exponential-1)^2)) ;&#x0A;exponential = exp(r/z)&#x0A;" forceGroup="4" method="2" switchingDistance="-1" type="CustomNonbondedForce" useLongRangeCorrection="0" useSwitchingFunction="0" version="2">
	<PerParticleParameters>
		<Parameter name="epsi"/>
		<Parameter name="charge"/>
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
		<Parameter default="1.2732761593863513" name="kappa"/>
		<Parameter default="3.141592653589793" name="pi"/>
		<Parameter default="8.85418781e-12" name="permittivity"/>
		<Parameter default="1.5458654465169685e-08" name="unitfactor"/>
		<Parameter default="80" name="Ss"/>
		<Parameter default=".25" name="z"/>
	</GlobalParameters>
	<EnergyParameterDerivatives/>
	<Particles>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".005" param2="1"/>
		<Particle param1=".65" param2="0"/>
	</Particles>
	<Exclusions>
		<Exclusion p1="1" p2="2"/>
		<Exclusion p1="2" p2="3"/>
		<Exclusion p1="3" p2="4"/>
	</Exclusions>
	<Functions/>
	<InteractionGroups/>
</Force>
"""
        self.assertMultiLineEqual(
            expected_xml, mm.XmlSerializer.serialize(self.potential.openmm_potential)
        )

    def test_initialise_globalparameters(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        self.assertEqual(None, self.potential.initalise_globalparameters())

    def test_create_bead_itp_contents(self):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        expected_contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
A 	 A 	 124 	 0.000000 	 A  	 6.161381E+00  	 5.000000E+00
R 	 R 	 124 	 1.000000 	 A  	 3.257717E+00  	 5.000000E+00
N 	 N 	 124 	 0.000000 	 A  	 5.370158E+00  	 5.000000E+00
D 	 D 	 124 	 -1.000000 	 A  	 2.936019E+00  	 5.000000E+00
C 	 C 	 124 	 0.000000 	 A  	 6.134649E+00  	 5.000000E+00
Q 	 Q 	 124 	 0.000000 	 A  	 5.665293E+00  	 5.000000E+00
E 	 E 	 124 	 -1.000000 	 A  	 2.936019E+00  	 5.000000E+00
G 	 G 	 124 	 0.000000 	 A  	 5.766273E+00  	 5.000000E+00
H 	 H 	 124 	 0.000000 	 A  	 5.958563E+00  	 5.000000E+00
I 	 I 	 124 	 0.000000 	 A  	 6.480332E+00  	 5.000000E+00
L 	 L 	 124 	 0.000000 	 A  	 6.500000E+00  	 5.000000E+00
K 	 K 	 124 	 1.000000 	 A  	 3.257717E+00  	 5.000000E+00
M 	 M 	 124 	 0.000000 	 A  	 6.262209E+00  	 5.000000E+00
F 	 F 	 124 	 0.000000 	 A  	 6.286036E+00  	 5.000000E+00
P 	 P 	 124 	 0.000000 	 A  	 6.121031E+00  	 5.000000E+00
S 	 S 	 124 	 0.000000 	 A  	 5.706906E+00  	 5.000000E+00
T 	 T 	 124 	 0.000000 	 A  	 5.727085E+00  	 5.000000E+00
W 	 W 	 124 	 0.000000 	 A  	 6.286036E+00  	 5.000000E+00
Y 	 Y 	 124 	 0.000000 	 A  	 5.942480E+00  	 5.000000E+00
V 	 V 	 124 	 0.000000 	 A  	 6.439951E+00  	 5.000000E+00
FA 	 FA 	 124 	 0.000000 	 A  	 4.312967E+00  	 3.500000E+00
FR 	 FR 	 124 	 1.000000 	 A  	 2.280402E+00  	 3.500000E+00
FN 	 FN 	 124 	 0.000000 	 A  	 3.759111E+00  	 3.500000E+00
FD 	 FD 	 124 	 -1.000000 	 A  	 2.055213E+00  	 3.500000E+00
FC 	 FC 	 124 	 0.000000 	 A  	 4.294254E+00  	 3.500000E+00
FQ 	 FQ 	 124 	 0.000000 	 A  	 3.965705E+00  	 3.500000E+00
FE 	 FE 	 124 	 -1.000000 	 A  	 2.055213E+00  	 3.500000E+00
FG 	 FG 	 124 	 0.000000 	 A  	 4.036391E+00  	 3.500000E+00
FH 	 FH 	 124 	 0.000000 	 A  	 4.170994E+00  	 3.500000E+00
FI 	 FI 	 124 	 0.000000 	 A  	 4.536233E+00  	 3.500000E+00
FL 	 FL 	 124 	 0.000000 	 A  	 4.550000E+00  	 3.500000E+00
FK 	 FK 	 124 	 1.000000 	 A  	 2.280402E+00  	 3.500000E+00
FM 	 FM 	 124 	 0.000000 	 A  	 4.383546E+00  	 3.500000E+00
FF 	 FF 	 124 	 0.000000 	 A  	 4.400225E+00  	 3.500000E+00
FP 	 FP 	 124 	 0.000000 	 A  	 4.284722E+00  	 3.500000E+00
FS 	 FS 	 124 	 0.000000 	 A  	 3.994834E+00  	 3.500000E+00
FT 	 FT 	 124 	 0.000000 	 A  	 4.008959E+00  	 3.500000E+00
FW 	 FW 	 124 	 0.000000 	 A  	 4.400225E+00  	 3.500000E+00
FY 	 FY 	 124 	 0.000000 	 A  	 4.159736E+00  	 3.500000E+00
FV 	 FV 	 124 	 0.000000 	 A  	 4.507965E+00  	 3.500000E+00


[ nonbond_params ]
; i    j    func   C    A

R 	 F 	 1 	 6.300000E+00 	 6.300000E+00 
R 	 Y 	 1 	 7.000000E+00 	 7.000000E+00 
R 	 W 	 1 	 8.700000E+00 	 8.700000E+00 
R 	 FF 	 1 	 6.300000E+00 	 6.300000E+00 
R 	 FY 	 1 	 7.000000E+00 	 7.000000E+00 
R 	 FW 	 1 	 8.700000E+00 	 8.700000E+00 
K 	 F 	 1 	 3.790000E+00 	 3.790000E+00 
K 	 Y 	 1 	 5.130000E+00 	 5.130000E+00 
K 	 W 	 1 	 6.260000E+00 	 6.260000E+00 
K 	 FF 	 1 	 3.790000E+00 	 3.790000E+00 
K 	 FY 	 1 	 5.130000E+00 	 5.130000E+00 
K 	 FW 	 1 	 6.260000E+00 	 6.260000E+00 
FR 	 F 	 1 	 6.300000E+00 	 6.300000E+00 
FR 	 Y 	 1 	 7.000000E+00 	 7.000000E+00 
FR 	 W 	 1 	 8.700000E+00 	 8.700000E+00 
FR 	 FF 	 1 	 6.300000E+00 	 6.300000E+00 
FR 	 FY 	 1 	 7.000000E+00 	 7.000000E+00 
FR 	 FW 	 1 	 8.700000E+00 	 8.700000E+00 
FK 	 F 	 1 	 3.790000E+00 	 3.790000E+00 
FK 	 Y 	 1 	 5.130000E+00 	 5.130000E+00 
FK 	 W 	 1 	 6.260000E+00 	 6.260000E+00 
FK 	 FF 	 1 	 3.790000E+00 	 3.790000E+00 
FK 	 FY 	 1 	 5.130000E+00 	 5.130000E+00 
FK 	 FW 	 1 	 6.260000E+00 	 6.260000E+00 

"""
        actual_contents = self.potential.create_bead_itp_contents()
        self.assertMultiLineEqual(expected_contents, actual_contents)

    @patch(
        "bpmsimulator.tablegenerators.onebpanonbondedpotential.open",
        new_callable=mock_open,
    )
    def test_create_tabulated_nonbonded_potentials(self, openmock):
        """Test expected parameters are set.

        Returns
        -------
        None.

        """
        actual_filename = self.potential.create_tabulated_nonbonded_potentials(
            self.actual_filename, ion_conc=150, temperature=300, sigma=0.6
        )
        self.assertEqual(actual_filename, self.actual_filename)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)
        with open(self.expected_catpi_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    def test_serialize(self):
        """Test expected information was set.

        Returns
        -------
        None.

        """
        func_form = """"""
        expected_dict = {
            "constants": {},
            "functional_form": func_form,
            "parameters": ["r"],
            "potential_type": ("NONBONDED", "OnebpaNonbondedCationPiPotential"),
        }
        actual_dict = self.potential.serialize()
        self.assertDictEqual(expected_dict, actual_dict)
