# -*- coding: utf-8 -*-
"""
1BPA cation pi Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import numpy as np
import textwrap
import simtk.openmm as mm
from simtk.openmm import app
from simtk import unit
from simtk.openmm.vec3 import Vec3
from bpmsimulator.classes.bond.bond import Bond
from bpmsimulator.generators.bondmapgenerator import generate_onebpa_protein_bondmap
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential
from bpmsimulator.classes.potential.onebpa.onebpacationpitpotential import OnebpaCationPiPotential
from bpmsimulator.classes.molecule.onebpaprotein import OnebpaProtein
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OneBPACationPiProtein(OnebpaProtein):
    """1BPA cation pi protein.
    
    Overload methods of a standard 1BPA protein to include required information
    for the specific cation-aromatic pi system interactions.
    
    """
    
    
    
    def cation_residues(self):
        ""
        cation_residues = []
        for index, bead in self.beads.items():
            if bead.name in ["LYS", "ARG"]:
                cation_residues.append(index)
        
        return cation_residues

    def aromatic_residues(self):
        ""
        aromatic_residues = []
        for index, bead in self.beads.items():
            if bead.name in ["PHE", "TYR", "TRP"]:
                aromatic_residues.append(index)
        return aromatic_residues
    
    def _chain_residues(self):
        ""
        chain_residues = []
        for index, bead in self.beads.items():
            if bead.name not in ["LYS", "ARG", "PHE", "TYR", "TRP"]:
                chain_residues.append(index)
        return chain_residues
    
    def update_potentials(self):
        ""
        LOGGER.info("updating bonding potential")
        if "BONDING" in self.potentials.keys() or "1BPABONDING" in self.potentials.keys():
            self._update_bond_potential()
        if "ANGULAR" in self.potentials.keys() or "1BPAANGULAR" in self.potentials.keys():
            self._update_angle_potential()
        if "DIHEDRAL" in self.potentials.keys() or "1BPADIHEDRAL" in self.potentials.keys():
            self._update_dihedral_potential()
        if "COULOMB" in self.potentials.keys() or "1BPACOULOMB" in self.potentials.keys():
            self._update_coulomb_potential()
        if "DISPERSION" in self.potentials.keys() or "1BPADISPERSION" in self.potentials.keys():
            self._update_dispersion_potential()
        if "CATIONPI" in self.potentials.keys() or "1BPACATIONPI" in self.potentials.keys():
            self._update_cationpi_potential()
        
        
        LOGGER.info("updating exclusions")
        self._update_exclusions()
        LOGGER.info("updating additional cation pi exclusions")
        self._update_cationpi_exclusions()
        
        
    def _update_cationpi_potential(self):
        ""
        beads_by_id = self.beads
        potential = self.potentials["CATIONPI"] if "CATIONPI" in self.potentials.keys() else self.potentials["CATIONPI"]
        LOGGER.info("Adding cation-pi force terms for %s", self.name)
        LOGGER.info("Existing parameters: %d", potential.openmm_potential.getNumParticles())
        for bead_id in self.cation_residues():
            potential.add_force(beads_by_id[bead_id])
        for bead_id in self.aromatic_residues():
            potential.add_force(beads_by_id[bead_id])
    
    
    def _update_cationpi_exclusions(self):
        ""
        beads_by_id = self.beads
        coulomb_potential = None
        dispersion_potential = None
        if "COULOMB" in self.potentials.keys() or "1BPACOULOMB" in self.potentials.keys():
            coulomb_potential = self.potentials["COULOMB"] if "COULOMB" in self.potentials.keys() else self.potentials["1BPACOULOMB"] 
        if "DISPERSION" in self.potentials.keys() or "1BPADISPERSION" in self.potentials.keys():
            dispersion_potential = self.potentials["DISPERSION"] if "DISPERSION" in self.potentials.keys() else self.potentials["1BPADISPERSION"]
        
        for cation_residue in self.cation_residues():
            for aromatic_residue in self.aromatic_residues():
                if coulomb_potential is not None:
                    coulomb_potential.add_exclusion(beads_by_id[cation_residue], beads_by_id[aromatic_residue])
                if dispersion_potential is not None:
                    dispersion_potential.add_exclusion(beads_by_id[cation_residue], beads_by_id[aromatic_residue])
    
    
    def to_ndx(self, chain_name="CHAIN", is_system=True):
        ""
        ndx_contents = ""
        if is_system:
            ndx_contents += "[SYSTEM]\n"
            indices = [str(bead +1) for bead in self.beads.keys()]
            
            ndx_contents += textwrap.fill("\t".join(indices)) +"\n"
        
        ndx_contents += "\n[{}]\n".format(chain_name)
        indices = [str(bead +1) for bead in self._chain_residues()]
        ndx_contents += textwrap.fill("\t".join(indices)) +"\n"
        
        ndx_contents += "[RK]\n"
        indices = [str(bead +1) for bead in self.cation_residues()]
        ndx_contents += textwrap.fill("\t".join(indices)) +"\n"
        
        ndx_contents += "[FYW]\n"
        indices = [str(bead +1) for bead in self.aromatic_residues()]
        ndx_contents += textwrap.fill("\t".join(indices)) +"\n"
        
        return ndx_contents 