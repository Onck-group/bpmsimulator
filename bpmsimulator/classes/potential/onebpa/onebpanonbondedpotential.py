# -*- coding: utf-8 -*-
"""
OnebpaNonbondedPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgenerator
import bpmsimulator.tablegenerators.coulombicpotentialcalculator as coulombcalc
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.nonbondedpotential import NonBondedPotential
from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi, OpenmmNonBondedPotential
from bpmsimulator.classes.abstract.gromacsapi import GromacsNonbondedPotentialApi
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaNonbondedPotential(Potential,NonBondedPotential,OpenmmPotentialApi, OpenmmNonBondedPotential, GromacsNonbondedPotentialApi):
    """Nonbonded potential for interactions betwween 1BPA monomers.
    
    """
    
    def __init__(self, ion_concentration, temperature, hydrophobicities=None,
                 charges=None, repulsions=None, alpha=None,
                 hydrophobic_strength=None,
                 electrostatic_pairs=False,
                 electrostatic_interactions=None,
                 nonbonded_pairs=False,
                 nonbonded_interactions=None):
        ""
        kappa = coulombcalc.kappa_calc(c=ion_concentration, T=temperature)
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
        self._openmm_potential = onebpaffgenerator.create_nonbondedpotetial(kappa)
        self._function = self.openmm_potential.getEnergyFunction()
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
    nonbonded_interactions={self._nonbonded_interactions})"""
    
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
        return "NONBONDED", "OnebpaNonbondedPotential"
    
    @property
    def functional_form(self):
        ""
        return self._function
    
    @property
    def parameters(self):
        ""
        return self._parameters
    
    @property
    def openmm_potential(self):
        ""
        return self._openmm_potential
    
    def initalise_globalparameters(self):
        ""
        
    def add_force(self, particle1):
        ""
        ordered_parameters = [particle1.hydrophobicity, particle1.charge]
        self.openmm_potential.addParticle(ordered_parameters)
    
    def add_exclusion(self, particle1, particle2):
        ""
        self.openmm_potential.addExclusion(particle1.id, particle2.id)
    
    def create_bead_itp_contents(self, **kwargs):
        "" # Create atomtype and general bead parameter sections.
        contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
"""
        contents += onebpadata.create_nb_forcefieldtable(atomtype_header=False,
                                                         hydrophobicities=self._hydrophobicities,
                                                         charges=self._charges,
                                                         repulsion=self._repulsions,
                                                         alpha=self._alpha,
                                                         hydrophobic_strength=self._hydrophobic_strength
                                                         ) +"\n"
        if self._electrostatic_pairs:
            contents += onebpadata.create_electrostatic_nonbonded_forcefield_table(nb_header=True,
                                                                                   electrostatic_interactions=self._electrostatic_interactions) +"\n"
        if self._nonbonded_pairs:
            contents += onebpadata.create_nonbonded_forcefield_pairs_table(nb_header=False,
                                                                           nonbonded_interactions=self._nonbonded_interactions) +"\n"
        return contents +"\n"
    def create_tabulated_nonbonded_potentials(self, filename, **kwargs):
        "" # Create tabulated (.xvg) potential files for nonbonded interactions.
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