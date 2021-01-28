# -*- coding: utf-8 -*-
"""
GROMACS API abstract classes.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from abc import ABC, abstractmethod


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class GromacsPotentialApi(ABC):
    """GROMACS Potential API Abstract class."""
    
    
    @abstractmethod
    def to_itp(self, **particles):
        ""
    
class GromacsMoleculeApi(ABC):
    """GROMACS Molecule API Abstract class."""
    
    
    @abstractmethod
    def to_ndx(self, group_name="SYSTEM", **kwargs):
        ""
        
class GromacsSystemAPI(ABC):
    """GROMACS System API Abstract class."""
    
    @abstractmethod
    def create_top_file(self, kwargs):
        ""
    
    @abstractmethod
    def create_system_pdb_file(self):
        ""
        
    @abstractmethod
    def create_system_ndx_file(self):
        ""
        
    @abstractmethod
    def component_itp_filenames(self):
        ""
    
    @abstractmethod
    def bead_itp_filename(self, filename):
        ""
        
    @property
    @abstractmethod
    def mdpfiles(self):
        ""

    @abstractmethod
    def tabulated_bonded_potentials(self, **kwargs):
        ""
    
    @abstractmethod
    def tabulated_nonbonded_potentials(self, filename, **kwargs):
        ""
    
    @abstractmethod
    def get_filename_data(self):
        ""
        
    @abstractmethod
    def get_gromacs_simulation_data(self, gen_files=False):
        ""
        