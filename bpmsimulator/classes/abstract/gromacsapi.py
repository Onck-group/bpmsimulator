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
        """Create itp file represnetation of the potential.

        Parameters
        ----------
        **particles : list of Particles
            Particle instances for itp to link in potential.
            Bonded potentials require 2 particles, angles require 3 particles,
            dihedrals require 4 particles to define them in an itp file.

        Returns
        -------
        str:
            itp file line representing potential.1

        """


class GromacsNonbondedPotentialApi(ABC):
    """GROMACS Nonbonded potential API abstract class."""

    @abstractmethod
    def create_bead_itp_contents(self, **kwargs):
        """"""  # Create atomtype and general bead parameter sections.

    @abstractmethod
    def create_tabulated_nonbonded_potentials(self, filename, **kwargs):
        """"""  # Create tabulated (.xvg) potential files for nonbonded interactions.


class GromacsDomainApi(ABC):
    """GROMACS Domain API"""
    
    @abstractmethod
    def monomers_to_itp(self):
        ""
    
    @abstractmethod
    def beads_to_itp(self):
        ""
    
    @abstractmethod
    def bonds_to_itp(self):
        ""
        
    @abstractmethod
    def angles_to_itp(self):
        ""
    
    @abstractmethod
    def dihedrals_to_itp(self):
        ""
    

class GromacsMoleculeApi(ABC):
    """GROMACS Molecule API Abstract class."""

    @abstractmethod
    def to_ndx(self, group_name="SYSTEM", **kwargs):
        """

        Parameters
        ----------
        group_name : TYPE, optional
            DESCRIPTION. The default is "SYSTEM".
        **kwargs : TYPE
            DESCRIPTION.

        Returns
        -------
        dict:
            Dictionary of different sections to be formatted into an ndx file.
            Each section contains a list of indices.

        """

    @abstractmethod
    def to_itp(self, name, nrexcl=3):
        """Method to write molecule ITP file.

        Parameters
        ----------
        name : TYPE
            DESCRIPTION.
        nrexcl : TYPE, optional
            DESCRIPTION. The default is 3.

        Returns
        -------
        None.

        """


class GromacsSystemAPI(ABC):
    """GROMACS System API Abstract class."""

    @abstractmethod
    def create_top_file(self, kwargs):
        """"""

    @abstractmethod
    def create_system_pdb_file(self):
        """"""

    @abstractmethod
    def create_system_ndx_file(self):
        """"""

    @abstractmethod
    def component_itp_filenames(self):
        """"""

    @abstractmethod
    def bead_itp_filename(self, filename):
        """"""

    @property
    @abstractmethod
    def mdpfiles(self):
        """"""

    @abstractmethod
    def tabulated_bonded_potentials(self, **kwargs):
        """"""

    @abstractmethod
    def tabulated_nonbonded_potentials(self, filename, **kwargs):
        """"""

    @abstractmethod
    def get_filename_data(self):
        """"""

    @abstractmethod
    def get_gromacs_simulation_data(self, gen_files=False):
        """"""
