# -*- coding: utf-8 -*-
"""
1BPA cation pi Multi domain Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
from bpmsimulator.classes.abstract.molecule import FoldedDomain
from bpmsimulator.classes.molecule.domain.onebpsdomain import OnebpsDomain
from bpmsimulator.classes.molecule.onebpamultidomaincationpiprotein import (
    OneBPAMultiDomainCationPiProtein,
    
)
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import (
    OnebpaAnglePotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import (
    OnebpaDihedralPotential,
)
from bpmsimulator.classes.potential.onebps.onebps_angle_potential import (
    OneBPSAnglePotential)
from bpmsimulator.classes.potential.onebps.onebps_dihedral_potential import ( 
    OneBPSDihedralPotential)
from bpmsimulator.classes.potential.onebps.onebps_bonded_potential import (
    OneBPSBondedPotential)
from bpmsimulator.classes.potential.nonbonded_1bpa_3bpn_potential import (
    Nonbonded1BPA3BPNPotential)
from bpmsimulator.classes.molecule.domain.onebpsdomain import OnebpsDomain
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonomer
from bpmsimulator.information import onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS = {
    "1BPABONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
    "1BPAANGULAR": OnebpaAnglePotential(),
    "1BPADIHEDRAL": OnebpaDihedralPotential(),
    "1BPSBONDING":OneBPSBondedPotential(),
    "1BPSANGULAR":OneBPSAnglePotential(),
    "1BPSDIHEDRAL":OneBPSDihedralPotential(),
    "NONBONDED": Nonbonded1BPA3BPNPotential(150, 300)
}

class OneBPAMultiDomainCationPiGlycoProtein(OneBPAMultiDomainCationPiProtein):
    ""
    
    def __eq__(self, other):
        """"""
        if not isinstance(other, OneBPAMultiDomainCationPiGlycoProtein):
            return False

        if (
            self.name == other.name
            and self.bondmap == other.bondmap
            and self.monomers == other.monomers
        ):
            return all(
                self.potentials[pot].serialize() == other.potentials[pot].serialize()
                for pot in self.potentials.keys()
            )
        else:
            return False
    
    def translate(self, translation_vector):
        """"""
        translated_domains = {
            domain_id: domain.translate(translation_vector)
            for domain_id, domain in self.domains.items()
        }
        return OneBPAMultiDomainCationPiGlycoProtein(
            self.name,
            domains=translated_domains,
            bondmap=self.bondmap,
            potentials=self.potentials,
            chain_id=self._chain_id,
            molecule_id=self.molecule_id,
        )
    
    def rotate(self, rotation_matrix):
        """"""
        rotated_domains = {
            domain_id: domain.rotate(rotation_matrix)
            for domain_id, domain in self.domains.items()
        }
        return OneBPAMultiDomainCationPiGlycoProtein(
            self.name,
            domains=rotated_domains,
            bondmap=self.bondmap,
            potentials=self.potentials,
            chain_id=self._chain_id,
            molecule_id=self.molecule_id,
        )
    
    def create_copy(
        self,
        bead_id_start=None,
        monomer_id_start=None,
        chain_id=None,
        molecule_id=None,
        potentials=copy.deepcopy(DEFAULT_POTENTIALS),
    ):
        """"""

        if bead_id_start is None and monomer_id_start is None:
            bead_id_start = self.bead_index_range["start"]
            monomer_id_start = bead_id_start
        elif monomer_id_start is not None:
            monomer_id_start = monomer_id_start
            bead_id_start = monomer_id_start
        elif bead_id_start is not None:
            monomer_id_start = bead_id_start
            bead_id_start = bead_id_start
        if chain_id is None:
            chain_id = self._chain_id
        if molecule_id is None:
            molecule_id = self.molecule_id
        LOGGER.debug(
            "ID start: %d Chain ID: %d Molecule ID: %d",
            bead_id_start,
            chain_id,
            molecule_id,
        )
        new_domains = {domain_name: self._create_domain_copy(domain, bead_id_start=bead_id_start,monomer_id_start=monomer_id_start,chain_id=chain_id,molecule_id=molecule_id, potentials=potentials) for domain_name, domain in self.domains.items()}

        new_bondmap = self.bondmap.create_copy(bead_id_start-self.bead_index_range["start"])
        return OneBPAMultiDomainCationPiGlycoProtein(
            self.name,
            domains=new_domains,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
        )

    def to_itp(self, name, nrexcl=3):
        """"""
        if self.bead_index_range["start"] == 0:
            monomer_itp_block = self.monomers_to_itp()
            bond_itp_block = self.bonds_to_itp()
            angle_itp_block = self.angles_to_itp()
            dihedral_itp_block = self.dihedrals_to_itp()
            vsite_itp_block = self.vsites_to_itp()
            
            itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name}	    {nrexcl}

[ atoms ]
; nr type resnr residue atom cgnr
{monomer_itp_block:s}

[ bonds ]
; i  j funct  c0  c1
{bond_itp_block:s}

{angle_itp_block:s}

{dihedral_itp_block:s}

{vsite_itp_block:s}

"""
            return itp_contents
        else:
            mol_zero_beadindex = self.create_copy(
                bead_id_start=0, potentials=copy.deepcopy(self.potentials)
            )
            return mol_zero_beadindex.to_itp(name, nrexcl=nrexcl)

    def _bond_to_itp(self, bond_indices):
        """"""
        particle1 = self.beads[bond_indices[0]]
        particle2 = self.beads[bond_indices[1]]
        #Back mapping required to get domains they are part of to determine potential to use.
        
        if isinstance(self._determine_bead_domain(particle1), OnebpsDomain) or isinstance(self._determine_bead_domain(particle2), OnebpsDomain):
            bonded_potential_key = "1BPSBONDING"
        elif "1BPABONDING" in self.potentials.keys():
            bonded_potential_key = "1BPABONDING"
        else:
            bonded_potential_key = "BONDING"
        
        return self.potentials[bonded_potential_key].to_itp(particle1, particle2)

    def angles_to_itp(self):
        """"""
        domain_angles = [domain.angles_to_itp() for domain_name, domain in self.domains.items() if not isinstance(domain, FoldedDomain)]
        inter_domain_angles_data = []
        for domain_names, inter_domain_angles in self.bondmap._inter_domain_angles.items():
            LOGGER.debug(f"Domains: {domain_names} Angles: {inter_domain_angles_data}")
            if not all(x in self.bondmap._ignore_angles for x in domain_names) and (not any([isinstance(self.domains[name], OnebpsDomain) for name in domain_names])):
                LOGGER.debug(f"Inter domain Angle ITP: {inter_domain_angles_data}")
                inter_domain_angles_data.extend([self._angle_to_itp(angle_indices) for angle_indices in inter_domain_angles])
        LOGGER.debug(f"Inter domain Angle ITP: {inter_domain_angles_data}")
        angle_itp = "\n".join([*domain_angles, *inter_domain_angles_data])
        return f'''[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
{angle_itp:s}'''
        
    def _angle_to_itp(self, angle_indices):
        """"""
        particle1 = self.beads[angle_indices[0]]
        particle2 = self.beads[angle_indices[1]]
        particle3 = self.beads[angle_indices[2]]
        angle_potential_key = (
            "1BPAANGULAR" if "1BPAANGULAR" in self.potentials.keys() else "ANGULAR"
        )
        return self.potentials[angle_potential_key].to_itp(
            particle1, particle2, particle3
        )

    def dihedrals_to_itp(self):
        """"""
        domain_dihedrals = [domain.dihedrals_to_itp() for domain_name, domain in self.domains.items() if not isinstance(domain, FoldedDomain)]
        inter_domain_dihedrals_data = []
        for domain_names, inter_domain_dihedrals in self.bondmap._inter_domain_dihedrals.items():
            if not all(x in self.bondmap._ignore_dihedrals for x in domain_names) and (not any([isinstance(self.domains[name], OnebpsDomain) for name in domain_names])):
                inter_domain_dihedrals_data.extend([self._dihedral_to_itp(dihedral_indices) for dihedral_indices in inter_domain_dihedrals if self._majority_isfolded(dihedral_indices)])
        dihedral_itp = "\n".join([*domain_dihedrals, *inter_domain_dihedrals_data])
        return f'''[ dihedrals ]
; ai    aj    ak    al    funct   table_number   k(kJ/mol)
{dihedral_itp:s}'''

    def _dihedral_to_itp(self, dihedral_indices):
        """"""
        particle1 = self.beads[dihedral_indices[0]]
        particle2 = self.beads[dihedral_indices[1]]
        particle3 = self.beads[dihedral_indices[2]]
        particle4 = self.beads[dihedral_indices[3]]
        dihedral_potential_key = (
            "1BPADIHEDRAL" if "1BPADIHEDRAL" in self.potentials.keys() else "DIHEDRAL"
        )
        return self.potentials[dihedral_potential_key].to_itp(
            particle1, particle2, particle3, particle4
        )

    def _saccharide_present(self, residue_indices):
        ""
        return any([isinstance(self.monomers[index], OnebpsMonomer) for index in residue_indices])
    
    def _majority_isfolded(self, residue_indices):
        ""
        if self._saccharide_present(residue_indices):
            return True
        is_folded = [self.monomers[index].is_folded for index in residue_indices]
        if sum(is_folded)/float(len(is_folded)) <= 0.5:
            return True
        else:
            return False
    
    def vsites_to_itp(self):
        """"""
        domain_vsites = [domain.vsites_to_itp() for domain_name, domain in self.domains.items() if isinstance(domain, OnebpsDomain)]
        vsite_itp = "\n".join(domain_vsites)
        return f'''[ virtual_sites2 ]
; ai \t aj \t ak \t func \t a
{vsite_itp:s}'''