# -*- coding: utf-8 -*-
"""
Onebps_nonbonded_potential class.

:Authors:
    Saber Shakibi <sbr-shakibi>
"""


import logging
import copy
# import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
from bpmsimulator.classes.abstract.gromacsapi import GromacsNonbondedPotentialApi
from bpmsimulator.information import onebps_data, onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpsNonbondedPotential(
    Potential, NonBondedPotential, GromacsNonbondedPotentialApi
):
    """Nonbonded potential for interactions betwween 1BPS beads."""

    def __init__(
        self,
        ion_concentration,
        temperature,
    ):
        """"""
        # kappa =coulombcalc.kappa_calc(c=ion_concentration, T=temperature)
        self._ion_concentration = ion_concentration
        self._temperature = temperature
        self._function = "tabulated"
        self._parameters = ["r"]

    def __repr__(self):
        """"""
        return f"""potential.onebpa.{self.__class__.__name__}({self._ion_concentration}, {self._temperature},)"""


    @property
    def constants(self):
        """"""
        return {}

    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "NONBONDED", "OnebpsNonbondedPotential"

    @property
    def functional_form(self):
        """"""
        return self._function

    @property
    def parameters(self):
        """"""
        return self._parameters

    def initalise_globalparameters(self):
        """"""

    def create_bead_itp_contents(self, **kwargs):
        """"""  # Create atomtype and general bead parameter sections.
        contents = onebps_data.create_nb_forcefieldtable(atomtype_header=True)
        return contents

    def create_tabulated_nonbonded_potentials(self, filename, **kwargs):
        """"""  # Create tabulated (.xvg) potential files for nonbonded interactions.
        return onebpadata.get_nonbonded_potential_filename(
            filename,
            ion_conc=self._ion_concentration,
            temperature=self._temperature,
            sigma=kwargs.get("sigma", 0.6),
        )

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
