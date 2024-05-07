# -*- coding: utf-8 -*-
"""
NonBondedPotential class for simulations involving 1BPA and 3BPN beads.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from openmm import unit
import copy
import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential

# from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi, OpenmmNonBondedPotential
from bpmsimulator.classes.abstract.gromacsapi import GromacsNonbondedPotentialApi
from bpmsimulator.information import (
    onebpadata, threebpndata, onebps_data, combined_forcefielddata, labeldata, crowderdata
)


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class Nonbonded1BPA3BPNPotential(
    Potential, NonBondedPotential, GromacsNonbondedPotentialApi
):
    """Non-bonded potential for interactions betwween 1BPA and 3BPN particles."""

    def __init__(
        self,
        ion_concentration,
        temperature,
        cation_pi=True,
        hydrophobicities=None,
        charges=None,
        repulsions=None,
        alpha=None,
        hydrophobic_strength=None,
        electrostatic_pairs=False,
        electrostatic_interactions=None,
        nonbonded_pairs=False,
        nonbonded_interactions=None,
        catpi=None,
        nucleotide_catpi=False,
        r_catpi=None,
    ):
        """"""
        kappa = coulombcalc.kappa_calc(c=ion_concentration, T=temperature)
        self._ion_concentration = ion_concentration
        self._temperature = temperature
        self._cation_pi = cation_pi
        self._onebpa = True
        self._hydrophobicities = self._get_hydrophobicities(hydrophobicities)
        self._charges = self._get_charges(charges)
        self._repulsions = self._get_repulsions(repulsions)
        self._alpha = self._get_alpha(alpha)
        self._hydrophobic_strength = self._get_hydrophobic_strength(
            hydrophobic_strength
        )
        self._electrostatic_pairs = electrostatic_pairs
        self._electrostatic_interactions = self._get_electrostatic_interactions(
            electrostatic_interactions
        )
        self._nonbonded_pairs = nonbonded_pairs
        self._nonbonded_interactions = self._get_nonbonded_interactions(
            nonbonded_interactions
        )
        self._catpi = self._get_catpi(catpi, nucleotide_catpi)
        self._nucleotide_catpi = nucleotide_catpi
        self._r_catpi = self._get_r_catpi(r_catpi)
        # self._openmm_potential = threebpnffgenerator.create_dispersion_potentail()
        self._function = ""
        self._parameters = ["r"]

    def __repr__(self):
        """"""
        return f"""potential.{self.__class__.__name__}({self._ion_concentration}, {self._temperature}, cation_pi={self._cation_pi},
    hydrophobicities={self._hydrophobicities},
    charges={self._charges},
    repulsions={self._repulsions},
    alpha={self._alpha},
    hydrophobic_strength={self._hydrophobic_strength},
    electrostatic_pairs={self._electrostatic_pairs},
    electrostatic_interactions={self._electrostatic_interactions},
    nonbonded_pairs={self._nonbonded_pairs},
    nonbonded_interactions={self._nonbonded_interactions},
    catpi={self._catpi},
    nucleotide_catpi={self._nucleotide_catpi},
    r_catpi={self._r_catpi})"""

    def _get_hydrophobicities(self, hydrophobicities):
        """"""
        hydrophobicity_values = copy.deepcopy(combined_forcefielddata.V2_1_parameters["hydrophobicities"])
        if hydrophobicities is not None:
            hydrophobicity_values.update(hydrophobicities)
        return hydrophobicity_values

    def _get_charges(self, charges):
        """"""
        charge_values = copy.deepcopy(combined_forcefielddata.V2_1_parameters["charges"])
        if charges is not None:
            charge_values.update(charge_values)
        return charge_values

    def _get_repulsions(self, repulsions):
        """"""
        repulsion_values = copy.deepcopy(combined_forcefielddata.V2_1_parameters["repulsions"])
        if repulsions is not None:
            repulsion_values.update(repulsions)
        return repulsion_values

    def _get_alpha(self, alpha):
        """"""
        if alpha is None:
            return copy.deepcopy(combined_forcefielddata.V2_1_parameters["alpha"])
        else:
            return alpha

    def _get_hydrophobic_strength(self, hydrophobic_strength):
        """"""
        if hydrophobic_strength is None:
            return copy.deepcopy(combined_forcefielddata.V2_1_parameters["hydrophobic_strength"])
        else:
            return hydrophobic_strength

    def _get_electrostatic_interactions(self, electrostatic_interactions):
        """"""
        electrostatic_values = copy.deepcopy(combined_forcefielddata.V2_1_parameters["electrostatic_interactions"])
        if electrostatic_interactions is not None:
            electrostatic_values.update(electrostatic_interactions)
        return electrostatic_values

    def _get_nonbonded_interactions(self, nonbonded_interactions):
        """"""
        nonbonded_ints = copy.deepcopy(onebpadata.V2_1_parameters["nonbonded_interactions"])
        if nonbonded_interactions is not None:
            nonbonded_ints = nonbonded_interactions
        return nonbonded_ints

    def _get_catpi(self, catpi, nucleotide_catpi):
        """"""
        catpi_values = copy.deepcopy(combined_forcefielddata.V2_1_parameters["catpi"])
        if nucleotide_catpi:
            catpi_values.update(threebpndata.DEFAULT_CATION_PI_EPSILON_DICT)
        if catpi is not None:
            catpi_values.update(catpi)
        return catpi_values

    def _get_r_catpi(self, r_catpi):
        """"""
        if r_catpi is None:
            return onebpadata.V2_1_parameters["r_catpi"]
        else:
            return r_catpi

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
        return "NONBONDED", "Nonbonded1BPA3BPNPotential"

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
        contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
"""
        contents += (
            onebpadata.create_nb_forcefieldtable(
                atomtype_header=False,
                hydrophobicities=self._hydrophobicities,
                charges=self._charges,
                repulsion=self._repulsions,
                alpha=self._alpha,
                hydrophobic_strength=self._hydrophobic_strength,
            )
            + "\n"
        )
        contents += (
            threebpndata.create_nb_forcefieldtable(
                atomtype_header=False,
                onebpa=True,
                hydrophobicities=self._hydrophobicities,
                charges=self._charges,
                repulsion=self._repulsions,
                alpha=self._alpha,
                hydrophobic_strength=self._hydrophobic_strength,
            )
            + "\n"
        )
        contents += labeldata.create_nb_forcefieldtable(
            atomtype_header=False,
            hydrophobicities=self._hydrophobicities,
            charges=self._charges,
            repulsion=self._repulsions,
            alpha=self._alpha,
            hydrophobic_strength=self._hydrophobic_strength,
        ) + "\n"
        contents += onebps_data.create_nb_forcefieldtable(atomtype_header=False,) + "\n"
        contents += (
            crowderdata.create_nb_forcefieldtable(
                atomtype_header=False,
                hydrophobicities=self._hydrophobicities,
                charges=self._charges,
                repulsion=self._repulsions,
                alpha=self._alpha,
                hydrophobic_strength=self._hydrophobic_strength,
            )
            + "\n"
        )

        if self._cation_pi or self._electrostatic_pairs or self._nonbonded_pairs:
            contents += """
[ nonbond_params ]
; i    j    func   C    A

"""

        if self._cation_pi:
            contents += (
                onebpadata.create_cat_pi_nonbonded_forcefield_table(
                    nb_header=False, catpi_interations=self._catpi
                )
                + "\n"
            )
            if self._nucleotide_catpi:
                contents += (
                    threebpndata.create_cat_pi_nonbonded_forcefield_table(
                        nb_header=False, catpi_interations=self._catpi
                    )
                    + "\n"
                )
        if self._electrostatic_pairs:
            contents += (
                onebpadata.create_electrostatic_nonbonded_forcefield_table(
                    nb_header=not self._catpi,
                    electrostatic_interactions=self._electrostatic_interactions,
                    electrostatic_bead_names=["NP", "E", "D", "K", "R", "FE", "FD", "FK", "FR"],
                )
                + "\n"
            )
        if self._nonbonded_pairs:
            contents += (
                onebpadata.create_nonbonded_forcefield_pairs_table(
                    nb_header=False, nonbonded_interactions=self._nonbonded_interactions
                )
                + "\n"
            )

        return contents + "\n"

    def create_tabulated_nonbonded_potentials(self, filename, **kwargs):
        """"""  # Create tabulated (.xvg) potential files for nonbonded interactions.
        if self._cation_pi:
            onebpadata.get_cationpipairpotential_filename(
                kwargs.get("catpifilename", "nonbondedtable_RK_FYW.xvg"),
                ion_conc=self._ion_concentration,
                temperature=self._temperature,
                rm=self._r_catpi,
            )
        else:
            onebpadata.get_nonbonded_potential_filename(
                kwargs.get("catpifilename", "nonbondedtable_RK_FYW.xvg"),
                ion_conc=self._ion_concentration,
                temperature=self._temperature,
                sigma=kwargs.get("sigma", 0.6),
            )
        return onebpadata.get_nonbonded_potential_filename(
            filename,
            ion_conc=self._ion_concentration,
            temperature=self._temperature,
            sigma=kwargs.get("sigma", 0.6),
        )

    def base_stacking_pairs_to_itp(self, base_indices):
        """"""
        if self._onebpa:
            c6 = (
                (4.0 / 3.0)
                * threebpndata.DNA_PAIR_EPSILONS["BBs"].value_in_unit(
                    threebpndata.unit.kilojoule_per_mole
                )
                * (0.47 / 0.6) ** 6
            )
            c12 = (
                threebpndata.DNA_PAIR_EPSILONS["BBs"].value_in_unit(
                    threebpndata.unit.kilojoule_per_mole
                )
                * (0.47 / 0.6) ** 8
            )
        else:
            c6 = (
                4
                * threebpndata.DNA_PAIR_EPSILONS["BBs"]
                * threebpndata.DNA_PAIR_SIGMAS["BBs"] ** 6
            )
            c6 = c6.value_in_unit(unit.kilojoule_per_mole * unit.nanometer**6)
            c12 = (
                4
                * threebpndata.DNA_PAIR_EPSILONS["BBs"]
                * threebpndata.DNA_PAIR_SIGMAS["BBs"] ** 12
            )
            c12 = c12.value_in_unit(unit.kilojoule_per_mole * unit.nanometer**12)
        nonbonded_line = "{:d}    {:d}    {:d}    {:E}    {:E}".format(
            base_indices[0] + 1, base_indices[1] + 1, 1, c6, c12
        )
        return nonbonded_line

    def base_stacking_exclusions_to_itp(self, base_indices):
        """"""
        nonbonded_line = "{:d}    {:d}".format(base_indices[0] + 1, base_indices[1] + 1)
        return nonbonded_line

    def serialize(self):
        """"""
        return {
            "constants": self.constants,
            "parameters": self.parameters,
            "potential_type": self.potential_type,
            "functional_form": self.functional_form,
        }
