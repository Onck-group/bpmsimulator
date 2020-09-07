# -*- coding: utf-8 -*-
"""
Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
from biomoleculemaker.classes.abstract.polymer import Polymer
from biomoleculemaker.classes.bond.bond import Bond
from biomoleculemaker.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from biomoleculemaker.classes.potential.onebpaanglepotential import OnebpaAnglePotential
from biomoleculemaker.classes.potential.onebpadihedralpotential import OnebpaDihedralPotential
import bpmparameterdata.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OnebpaProtein(Polymer):
    """Protein class"""
    
    def __init__(self, name, monomers=None, bondmap=None,
                 potentials={"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential()}):
        ""
        self._name = name
        self._monomers = monomers
        self._bondmap = bondmap
        self._potentials = potentials
    
    @property
    def name(self):
        ""
        return self._name
    
    @property
    def monomers(self):
        ""
        return self._monomers
    
    @property
    def bondmap(self):
        ""
        return self._bondmap
        
    @property
    def potentials(self):
        ""
        return self._potentials
        
    @property
    def bonding_pairs(self):
        ""
        return self.bondmap.bonding_pairs
    @property
    def angular_trios(self):
        ""
        return self.bondmap.angular_trios
    @property
    def dihedral_quartets(self):
        ""
        return self.bondmap.dihedral_quartets
    
    def to_pdb(self, title="CHAIN",model=1):
        ""
        pdb_contents = """TITLE     {:s}
MODEL        {:d}
{:s}
{:s}
TER
ENDMDL
""".format(title, model, self.beads_to_pdb(), self.bonds_to_pdb())
        return pdb_contents
        
    def beads_to_pdb(self):
        ""
        bead_pdb_lines = [self.monomers[index].to_pdb() for index in sorted(self.monomers.keys())]
        return "\n".join(bead_pdb_lines)
        
    def bonds_to_pdb(self):
        ""
        bond_pdb_lines = [Bond.to_pdb_conect(self.monomers[bond_pair[0]].beads[0],
                                             self.monomers[bond_pair[1]].beads[0]) for bond_pair in self.bonding_pairs]
        return "\n".join(bond_pdb_lines)
    
    def to_itp(self, name, nrexcl=3):
        ""
        itp_contents = """[ moleculetype ]
; Name      nrexcl
{:s}	    {:d}

[ atoms ]
; nr type resnr residue atom cgnr
{:s}

[ bonds ]
; i  j funct   c0       c1
{:s}

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
{:s}

[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
{:s}

""".format(name,nrexcl, self.monomers_to_itp(), self.bonds_to_itp(), self.angles_to_itp(),
           self.dihedrals_to_itp())
        return itp_contents

    def monomers_to_itp(self):
        ""
        monomers_itp_lines = [self.monomers[index].to_top() for index in sorted(self.monomers.keys())]
        return "\n".join(monomers_itp_lines)
        
    def bonds_to_itp(self):
        ""
        bonds_itp_lines = [self._bond_to_itp(bond_pair) for bond_pair in self.bonding_pairs]
        return "\n".join(bonds_itp_lines)
    
    def _bond_to_itp(self, bond_indices):
        ""
        particle1 = self.monomers[bond_indices[0]].beads[0]
        particle2 = self.monomers[bond_indices[1]].beads[0]
        return self.potentials["BONDING"].to_itp(particle1, particle2)
    
    def angles_to_itp(self):
        ""
        angles_itp_lines = [self._angle_to_itp(angle_indices) for angle_indices in self.angular_trios]
        return "\n".join(angles_itp_lines)
        
    def _angle_to_itp(self, angle_indices):
        ""
        particle1 = self.monomers[angle_indices[0]].beads[0]
        particle2 = self.monomers[angle_indices[1]].beads[0]
        particle3 = self.monomers[angle_indices[2]].beads[0]
        return self.potentials["ANGULAR"].to_itp(particle1, particle2, particle3)
    def dihedrals_to_itp(self):
        ""
        dihedrals_itp_lines = [self._dihedral_to_itp(dihedral_indices) for dihedral_indices in self.dihedral_quartets]
        return "\n".join(dihedrals_itp_lines)
    
    def _dihedral_to_itp(self, dihedral_indices):
        ""
        particle1 = self.monomers[dihedral_indices[0]].beads[0]
        particle2 = self.monomers[dihedral_indices[1]].beads[0]
        particle3 = self.monomers[dihedral_indices[2]].beads[0]
        particle4 = self.monomers[dihedral_indices[3]].beads[0]
        
        return self.potentials["DIHEDRAL"].to_itp(particle1, particle2, particle3, particle4)
    
    def to_ndx(self):
        ""
        ndx_contents = "[SYSTEM]"
        indices = [str(monomer) for monomer in self.monomers.keys()]
        ndx_contents += "\n" + "\n".join(indices)
        return ndx_contents +"\n"
    
    def serialize(self):
        ""
        serialisation = {"name": self.name}
        serialisation["potentials"] = {key:value.serialize() for key, value in self.potentials.items()}
        serialisation["monomers"] = {key:value.serialize() for key, value in self.monomers.items()}
        serialisation["bonds"] = self.bondmap.serialize()
        return serialisation