# -*- coding: utf-8 -*-
"""
ThreebpnnonBondedPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from openmm import unit
import copy
# import bpmsimulator.forcefieldmakers.threebpnffgenerator as threebpnffgenerator
# import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
# from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi, OpenmmNonBondedPotential
from bpmsimulator.classes.abstract.gromacsapi import GromacsNonbondedPotentialApi
import bpmsimulator.information.threebpndata as threebpndata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class ThreebpnNonbondedPotential(Potential,NonBondedPotential, GromacsNonbondedPotentialApi):
    """Non-bonded potential for interactions betwween 3BPN monomers.
    
    """
    
    def __init__(self,ion_concentration, temperature, sigmoidal=True, onebpa=True,
                 hydrophobicities=None, charges=None, repulsions=None,
                 alpha=None, hydrophobic_strength=None,
                 electrostatic_pairs=False,
                 electrostatic_interactions=None,
                 nonbonded_pairs=False,
                 nonbonded_interactions=None
                 ):
        ""
        # kappa = coulombcalc.kappa_calc(c=ion_concentration, T=temperature)
        self._ion_concentration = ion_concentration
        self._temperature = temperature
        self._sigmoidal = sigmoidal
        self._onebpa = onebpa
        self._hydrophobicities = self._get_hydrophobicities(hydrophobicities,onebpa)
        self._charges = self._get_charges(charges)
        self._repulsions = self._get_repulsions(repulsions)
        self._alpha = self._get_alpha(alpha)
        self._hydrophobic_strength = self._get_hydrophobic_strength(hydrophobic_strength)
        self._electrostatic_pairs = electrostatic_pairs
        self._electrostatic_interactions = self._get_electrostatic_interactions(electrostatic_interactions)
        self._nonbonded_pairs = nonbonded_pairs
        self._nonbonded_interactions = self._get_nonbonded_interactions(nonbonded_interactions)
        # self._openmm_potential = threebpnffgenerator.create_dispersion_potentail()
        self._function = ""
        self._parameters = ["r"]
    
    def __repr__(self):
        ""
        return f"""potential.threebpn.{self.__class__.__name__}({self._ion_concentration}, {self._temperature},
    sigmoidal={self._sigmoidal}, onebpa={self._onebpa},
    hydrophobicities={self._hydrophobicities},
    charges={self._charges},
    repulsions={self._repulsions},
    alpha={self._alpha},
    hydrophobic_strength={self._hydrophobic_strength},
    electrostatic_pairs={self._electrostatic_pairs},
    electrostatic_interactions={self._electrostatic_interactions},
    nonbonded_pairs={self._nonbonded_pairs},
    nonbonded_interactions={self._nonbonded_interactions})"""
    
    def _get_hydrophobicities(self, hydrophobicities,onebpa):
        ""
        if onebpa:
            hydrophobicity_values = copy.deepcopy(threebpndata.NA_1BPA_HYDROPHOBICITIES)
        else:
            hydrophobicity_values = {}
        if hydrophobicities is not None:
            hydrophobicity_values.update(hydrophobicities)
        return hydrophobicity_values
        
    def _get_charges(self, charges):
        ""
        charge_values = copy.deepcopy(threebpndata.BEAD_CHARGES)
        if charges is not None:
            charge_values.update(charge_values)
        return charge_values
    
    def _get_repulsions(self, repulsions):
        ""
        repulsion_values = copy.deepcopy(threebpndata.STANDARD_V1_NA_1BPA_REPULSIONS)
                                         
        if repulsions is not None:
            repulsion_values.update(repulsions)
        return repulsion_values
    
    def _get_alpha(self, alpha):
        ""
        if alpha is None:
            return threebpndata.onebpadata.DEFAULT_ALPHA_V1
        else:
            return alpha
    
    def _get_hydrophobic_strength(self, hydrophobic_strength):
        ""
        if hydrophobic_strength is None:
            return threebpndata.onebpadata.DEFAULT_eps_HP_v1
        else:
            return hydrophobic_strength
    
    def _get_electrostatic_interactions(self, electrostatic_interactions):
        ""
        electrostatic_values = threebpndata.onebpadata.create_electrostatic_dict(beads=["NP"])
        if electrostatic_interactions is not None:
            electrostatic_values.update(electrostatic_interactions)
        return electrostatic_values

    def _get_nonbonded_interactions(self, nonbonded_interactions):
        ""
        return nonbonded_interactions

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
        return "NONBONDED", "ThreebpnNonbondedPotential"
    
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
        contents= threebpndata.create_nb_forcefieldtable(onebpa=self._onebpa,
                                                      hydrophobicities=self._hydrophobicities,
                                                      charges=self._charges,
                                                      repulsion=self._repulsions,
                                                      alpha=self._alpha,
                                                      hydrophobic_strength=self._hydrophobic_strength)
        if self._nonbonded_pairs:
            contents += threebpndata.onebpadata.create_nonbonded_forcefield_pairs_table(nb_header=False,
                                                                           nonbonded_interactions=self._nonbonded_interactions) +"\n"
        return contents

    def create_tabulated_nonbonded_potentials(self, filename, **kwargs):
        "" # Create tabulated (.xvg) potential files for nonbonded interactions.
        return threebpndata.get_nonbonded_potential_filename(filename,
                                                               ion_conc=self._ion_concentration,
                                                               temperature=self._temperature,
                                                               sigma=kwargs.get("sigma", 0.6),
                                                               sigmoidal=self._sigmoidal,
                                                               onebpa=self._onebpa)
    
    def base_stacking_pairs_to_itp(self, base_indices):
        ""
        if self._onebpa:
            c6 = (4.0/3.0)* threebpndata.DNA_PAIR_EPSILONS["BBs"].value_in_unit(threebpndata.unit.kilojoule_per_mole) * (0.47/0.6)**6
            c12 = threebpndata.DNA_PAIR_EPSILONS["BBs"].value_in_unit(threebpndata.unit.kilojoule_per_mole) * (0.47/0.6)**8
        else:
            c6 = 4* threebpndata.DNA_PAIR_EPSILONS["BBs"] * threebpndata.DNA_PAIR_SIGMAS["BBs"] **6
            c6 = c6.value_in_unit(unit.kilojoule_per_mole * unit.nanometer**6)
            c12 = 4* threebpndata.DNA_PAIR_EPSILONS["BBs"] * threebpndata.DNA_PAIR_SIGMAS["BBs"] **12
            c12 = c12.value_in_unit(unit.kilojoule_per_mole * unit.nanometer**12)
        nonbonded_line = "{:d}    {:d}    {:d}    {:E}    {:E}".format(base_indices[0]+1,
                                                                       base_indices[1]+1,
                                                                       1,
                                                                       c6,
                                                                       c12)
        return nonbonded_line
    
    def base_stacking_exclusions_to_itp(self, base_indices):
        ""
        nonbonded_line = "{:d}    {:d}".format(base_indices[0]+1,
                                               base_indices[1]+1)
        return nonbonded_line
    
    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}