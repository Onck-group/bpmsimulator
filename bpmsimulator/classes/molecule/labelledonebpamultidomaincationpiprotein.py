# -*- coding: utf-8 -*-
"""
1BPA cation pi Multi domain Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
from bpmsimulator.classes.abstract.molecule import FoldedDomain
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import (
    OnebpaAnglePotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import (
    OnebpaDihedralPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpanonbondedcationpipotential import (
    OnebpaNonbondedCationPiPotential,
)
from bpmsimulator.classes.potential.label.labelbondedpotential import LabelBondedPotential
from bpmsimulator.classes.potential.label.labelanglepotential import LabelAnglePotential
from bpmsimulator.classes.molecule.domain.onebpadomain import OnebpaDomain
from bpmsimulator.classes.molecule.domain.labeldomain import LabelDomain
from bpmsimulator.classes.molecule.onebpamultidomaincationpiprotein import (
    OneBPAMultiDomainCationPiProtein,
    
)

import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS = {
    "1BPABONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
    "1BPAANGULAR": OnebpaAnglePotential(),
    "1BPADIHEDRAL": OnebpaDihedralPotential(),
    "LABELBONDING": LabelBondedPotential(),
    "LABELANGULAR": LabelAnglePotential(),
    "NONBONDED": OnebpaNonbondedCationPiPotential(150.0, 300),
    }

class LabelledOneBPAMultiDomainCationPiProtein(OneBPAMultiDomainCationPiProtein):
    ""
    
    
    
    def translate(self, translation_vector):
        """"""
        translated_domains = {
            domain_id: domain.translate(translation_vector)
            for domain_id, domain in self.domains.items()
        }
        return LabelledOneBPAMultiDomainCationPiProtein(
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
        return LabelledOneBPAMultiDomainCationPiProtein(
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
        return OneBPAMultiDomainCationPiProtein(
            self.name,
            domains=new_domains,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
        )

    def _bead_domain_type(self, bead):
        """"""
        for domain_name, domain in self.domains.items():
            if bead.id >= domain.bead_index_range["start"] and bead.id <= domain.bead_index_range["end"]:
                return type(domain)
    def _bead_domain_types(self, *beads):
        """"""
        return [self._bead_domain_type(bead) for bead in beads]

    def bonds_to_itp(self):
        """"""
        
        domain_bonds = [domain.bonds_to_itp() for domain_name, domain in self.domains.items() if not isinstance(domain, FoldedDomain)]
        
        inter_domain_bond = [self._bond_to_itp(bond_pair) for bond_pair in self.bondmap._inter_domain_bonds.values()]
        domain_constraints = [domain.constraints_to_itp() for domain_name, domain in self.domains.items() if isinstance(domain, FoldedDomain)]
        if len(domain_constraints) >0:
            domain_constraints = [
                "; Bonded Network to constrain system.",
                *domain_constraints
                ]
        return "\n".join([*domain_bonds, *inter_domain_bond, *domain_constraints])
        
    def _bond_to_itp(self, bond_indices):
        """"""
        particle1 = self.beads[bond_indices[0]]
        particle2 = self.beads[bond_indices[1]]
        particle_domains = self._bead_domain_types(particle1, particle2)
        if all([isinstance(domain, OnebpaDomain) for domain in particle_domains]):
            bonded_potential_key = (
            "1BPABONDING" if "1BPABONDING" in self.potentials.keys() else "BONDING"
        )
        else:
            bonded_potential_key = (
            "LABELBONDING" if "LABELBONDING" in self.potentials.keys() else "BONDING"
        )
        return self.potentials[bonded_potential_key].to_itp(particle1, particle2)

    def angles_to_itp(self):
        """"""
        domain_angles = [domain.angles_to_itp() for domain_name, domain in self.domains.items() if not isinstance(domain, FoldedDomain)]
        inter_domain_angles_data = []
        for domain_names, inter_domain_angles in self.bondmap._inter_domain_angles.items():
            LOGGER.debug(f"Domains: {domain_names} Angles: {inter_domain_angles_data}")
            if not all(x in self.bondmap._ignore_angles for x in domain_names):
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
        particle_domains = self._bead_domain_types(particle1, particle2, particle3)
        if all([isinstance(domain, OnebpaDomain) for domain in particle_domains]):
            angle_potential_key = (
                "1BPAANGULAR" if "1BPAANGULAR" in self.potentials.keys() else "ANGULAR"
            )
        else:
            angle_potential_key = (
                "LABELANGULAR" if "LABELANGULAR" in self.potentials.keys() else "ANGULAR"
            )
            
        return self.potentials[angle_potential_key].to_itp(
            particle1, particle2, particle3
        )

    def dihedrals_to_itp(self):
        """"""
        domain_dihedrals = [domain.dihedrals_to_itp() for domain_name, domain in self.domains.items() if not isinstance(domain, (FoldedDomain, LabelDomain))]
        inter_domain_dihedrals_data = []
        for domain_names, inter_domain_dihedrals in self.bondmap._inter_domain_dihedrals.items():
            if not all(x in self.bondmap._ignore_dihedrals for x in domain_names):
                inter_domain_dihedrals_data.extend([self._dihedral_to_itp(dihedral_indices) for dihedral_indices in inter_domain_dihedrals if self._majority_isfolded(dihedral_indices)])
        inter_domain_dihedrals_data = [inter_domain_dihedral for inter_domain_dihedral in inter_domain_dihedrals_data if inter_domain_dihedral is not None]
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
        particle_domains = self._bead_domain_types(particle1, particle2)
        if all([isinstance(domain, OnebpaDomain) for domain in particle_domains]):
            dihedral_potential_key = (
                "1BPADIHEDRAL" if "1BPADIHEDRAL" in self.potentials.keys() else "DIHEDRAL"
            )
        else:
            dihedral_potential_key = (
                "LABELDIHEDRAL" if "LABELDIHEDRAL" in self.potentials.keys() else "DIHEDRAL"
            )
        if dihedral_potential_key in self.potentials.keys():
            return self.potentials[dihedral_potential_key].to_itp(
            particle1, particle2, particle3, particle4
        )
        else:
            return None
        