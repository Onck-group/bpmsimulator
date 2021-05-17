# -*- coding: utf-8 -*-
"""
OnebpaDihedralPotential class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import simtk.openmm as mm
import bpmsimulator.forcefieldmakers.onebpaffgenerator as onebpaffgenerator
from bpmsimulator.classes.abstract.potential import Potential
from bpmsimulator.classes.abstract.gromacsapi import GromacsPotentialApi
from bpmsimulator.classes.abstract.openmmapi import OpenmmPotentialApi

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaDihedralAnalyticPotential(Potential,GromacsPotentialApi,OpenmmPotentialApi):
    """Dihedral potential for interactions betwween 1BPA monomers.
    
    """
    
    def __init__(self, **kwargs):
        ""
        
        self._parameters = ["phi"]
        self._function = "tabulated"
        self._openmm_potential = onebpaffgenerator.create_torsion_potential()
        self._torsion_parameters  = onebpaffgenerator.dihedral_potential_parameters()
        self._torsion_map = {11: 'GG', 
                             12: 'GP',
                             13: 'GX',
                             21: 'PG',
                             22: 'PP', 
                             23: 'PX',
                             31: 'XG',
                             32: 'XP',
                             33:'XX',}

    def __repr__(self):
        ""
        return f"potential.onebpa.{self.__class__.__name__}()"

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
        return "DIHEDRAL", "OnebpaDihedralPotential"
    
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
    
    def add_force(self, particle1, particle2, particle3, particle4):
        ""
        parameters = self._torsion_parameters_resolver(particle1, particle2, particle3, particle4)
        self.openmm_potential.addTorsion(particle1.id, particle2.id, particle3.id,
                                         particle4.id, parameters)
    
    
    
    def _torsion_parameters_resolver(self, particle1, particle2, particle3, particle4):
        ""
        dihedral_type = self._dihedral_type(particle1, particle2, particle3, particle4)
        parameter_key = self._torsion_map[dihedral_type]
        parameter_dict = self._torsion_parameters[parameter_key]
        return [parameter_dict[key] for key in ["a{}".format(i + 1) for i in range(13)]]
    
    def initalise_globalparameters(self):
        ""
    
    def to_itp(self, particle1=None, particle2=None, particle3=None,
               particle4=None):
        ""
        dihedral_type = self._dihedral_type(particle1, particle2, particle3, particle4)
        
        itp_line = '{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:d}'.format(particle1.id +1,
                                                                     particle2.id+1,
                                                                     particle3.id+1, 
                                                                     particle4.id+1, 8, dihedral_type, 1)
        return itp_line
        
    def _dihedral_type(self,particle1, particle2, particle3, particle4):
        ""
        return int("{}{}".format(self._particle_class(particle2),
                                     self._particle_class(particle3)))
    
    def _particle_class(self, particle):
        ""
        if particle.name == "GLY":
            return 1
        elif particle.name == "PRO":
            return 2
        else:
            return 3
    
    def serialize(self):
        ""
        return {"constants":self.constants,
                "parameters":self.parameters,
                "potential_type":self.potential_type,
                "functional_form":self.functional_form}