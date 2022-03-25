# -*- coding: utf-8 -*-
"""
OnebpaNonbondedCationPiPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
# import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgenerator
# import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
# from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi, OpenmmNonBondedPotential
from bpmsimulator.classes.abstract.gromacsapi import GromacsNonbondedPotentialApi
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaNonbondedCationPiPotential(Potential,NonBondedPotential, GromacsNonbondedPotentialApi):
    """Nonbonded potential for interactions betwween 1BPA Cation-Pi monomers.
    
    """
    
    def __init__(self, ion_concentration, temperature,
                 hydrophobicities=None, charges=None,
                 repulsions=None,
                 alpha=None,
                 hydrophobic_strength=None,
                 electrostatic_pairs=False,
                 electrostatic_interactions=None,
                 nonbonded_pairs=False,
                 nonbonded_interactions=None,
                 catpi=None,
                 r_catpi=None):
        ""
        # kappa =coulombcalc.kappa_calc(c=ion_concentration, T=temperature)
        self._ion_concentration = ion_concentration
        self._temperature = temperature
        self._hydrophobicities = self._get_hydrophobicities(hydrophobicities)
        self._charges = self._get_charges(charges)
        self._repulsions = self._get_repulsions(repulsions)
        self._alpha = self._get_alpha(alpha)
        self._hydrophobic_strength = self._get_hydrophobic_strength(hydrophobic_strength)
        self._electrostatic_pairs = electrostatic_pairs
        self._electrostatic_interactions = self._get_electrostatic_interactions(electrostatic_interactions)
        self._nonbonded_pairs = nonbonded_pairs
        self._nonbonded_interactions = self._get_nonbonded_interactions(nonbonded_interactions)
        self._catpi = self._get_catpi(catpi)
        self._r_catpi = self._get_r_catpi(r_catpi)
        self._function = "" # TODO update this with full functional form for reference- use OpenMM syntax
        self._parameters = ["r"]
    
    def __repr__(self):
        ""
        return f"""potential.onebpa.{self.__class__.__name__}({self._ion_concentration}, {self._temperature},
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
    r_catpi={self._r_catpi})"""

    def _get_hydrophobicities(self, hydrophobicities):
        ""
        hydrophobicity_values = copy.deepcopy(onebpadata.DEFAULT_HP_DICT_V2)
        if hydrophobicities is not None:
            hydrophobicity_values.update(hydrophobicities)
        return hydrophobicity_values
        
    def _get_charges(self, charges):
        ""
        charge_values = copy.deepcopy(onebpadata.DEFAULT_charge)
        if charges is not None:
            charge_values.update(charge_values)
        return charge_values
    
    def _get_repulsions(self, repulsions):
        ""
        repulsion_values = copy.deepcopy(onebpadata.STANDARD_V2_REPULSION)
        if repulsions is not None:
            repulsion_values.update(repulsions)
        return repulsion_values
    
    def _get_alpha(self, alpha):
        ""
        if alpha is None:
            return onebpadata.DEFAULT_ALPHA_V2
        else:
            return alpha
    
    def _get_hydrophobic_strength(self, hydrophobic_strength):
        ""
        if hydrophobic_strength is None:
            return onebpadata.DEFAULT_eps_HP_v2
        else:
            return hydrophobic_strength

    def _get_electrostatic_interactions(self, electrostatic_interactions):
        ""
        electrostatic_values = onebpadata.create_electrostatic_dict(eps_value=onebpadata.eps_rep_v2)
        if electrostatic_interactions is not None:
            electrostatic_values.update(electrostatic_interactions)
        return electrostatic_values

    def _get_nonbonded_interactions(self, nonbonded_interactions):
        ""
        nonbonded_ints = onebpadata.create_nonbonded_pairs_dict(eps_value=onebpadata.eps_rep_v2)
        if nonbonded_interactions is not None:
            nonbonded_ints.update(nonbonded_interactions)
        return nonbonded_ints

    def _get_catpi(self, catpi):
        ""
        catpi_values = copy.deepcopy(onebpadata.DEFAULT_CATION_PI_EPSILON_DICT_V2)
        if catpi is not None:
            catpi_values.update(catpi)
        return catpi_values

    def _get_r_catpi(self, r_catpi):
        ""
        if r_catpi is None:
            return onebpadata.r_catpi_v2
        else:
            return r_catpi

    @property
    def constants(self):
        ""
        return {}
    
    @property
    def potential_type(self):
        """Potential type.

        Returns
        -------
        tuple
            Type and class implementation for the potential.

        """
        return "NONBONDED", "OnebpaNonbondedCationPiPotential"
    
    @property
    def functional_form(self):
        ""
        return self._function
    
    @property
    def parameters(self):
        ""
        return self._parameters
    
    def initalise_globalparameters(self):
        ""
    

    def create_bead_itp_contents(self, **kwargs):
        "" # Create atomtype and general bead parameter sections.
        contents = onebpadata.create_cat_pi_forcefieldtable(hydrophobicities=self._hydrophobicities,
                                                        charges=self._charges,
                                                        repulsion=self._repulsions,
                                                        alpha=self._alpha,
                                                        hydrophobic_strength=self._hydrophobic_strength,
                                                        electrostatic_pairs=self._electrostatic_pairs,
                                                        electrostatic_interactions=self._electrostatic_interactions,
                                                        catpi=self._catpi)
        if self._nonbonded_pairs:
            contents += onebpadata.create_nonbonded_forcefield_pairs_table(nb_header=False,
                                                                           nonbonded_interactions=self._nonbonded_interactions) +"\n"
        return contents


    def create_tabulated_nonbonded_potentials(self, filename, **kwargs):
        "" # Create tabulated (.xvg) potential files for nonbonded interactions.
        onebpadata.get_cationpipairpotential_filename(kwargs.get("catpifilename", "nonbondedtable_RK_FYW.xvg"),
                                                          ion_conc=self._ion_concentration,
                                                          temperature=self._temperature,
                                                          rm=self._r_catpi)
        return onebpadata.get_nonbonded_potential_filename(filename,
                                                               ion_conc=self._ion_concentration,
                                                               temperature=self._temperature,
                                                               sigma=kwargs.get("sigma", 0.6))
    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}