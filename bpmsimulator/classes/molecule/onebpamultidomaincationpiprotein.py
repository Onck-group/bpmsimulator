# -*- coding: utf-8 -*-
"""
1BPA cation pi Multi domain Protein class.

:Authors:
    Mark Driver <mdd31>
"""


import logging
import copy
from bpmsimulator.classes.abstract.molecule import FoldedDomain
from bpmsimulator.generators.bondmapgenerator import generate_onebpa_protein_bondmap
from bpmsimulator.generators.constraintmapgenerator import create_constraint_map
from bpmsimulator.classes.molecule.onebpamultidomainprotein import (
    OneBPAMultiDomainProtein,
    
)
from bpmsimulator.classes.molecule.domain.onebpacationpidomain import DEFAULT_POTENTIALS
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class OneBPAMultiDomainCationPiProtein(OneBPAMultiDomainProtein):
    ""
    
    
    def cation_residues(self):
        """"""
        cation_residues = []
        for index, bead in self.beads.items():
            if bead.name in ["LYS", "ARG"]:
                cation_residues.append(index)

        return cation_residues

    def aromatic_residues(self):
        """"""
        aromatic_residues = []
        for index, bead in self.beads.items():
            if bead.name in ["PHE", "TYR", "TRP"]:
                aromatic_residues.append(index)
        return aromatic_residues

    def _chain_residues(self):
        """"""
        chain_residues = []
        for index, bead in self.beads.items():
            if bead.name not in ["LYS", "ARG", "PHE", "TYR", "TRP"]:
                chain_residues.append(index)
        return chain_residues
    
    def translate(self, translation_vector):
        """"""
        translated_domains = {
            domain_id: domain.translate(translation_vector)
            for domain_id, domain in self.domains.items()
        }
        return OneBPAMultiDomainCationPiProtein(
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
        return OneBPAMultiDomainCationPiProtein(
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
        new_domains = {domain_name: self._create_domain_copy(domain, bead_id_start=bead_id_start,monomer_id_start=monomer_id_start,chain_id=chain_id,molecule_id=molecule_id, potentials=copy.deepcopy(DEFAULT_POTENTIALS)) for domain_name, domain in self.domains.items()}

        new_bondmap = self.bondmap.create_copy(bead_id_start-self.bead_index_range["start"])
        return OneBPAMultiDomainCationPiProtein(
            self.name,
            domains=new_domains,
            bondmap=new_bondmap,
            potentials=potentials,
            chain_id=chain_id,
            molecule_id=molecule_id,
        )
    
    def to_ndx(self, chain_name="MOLECULE", is_system=True, **kwargs):
        """"""
        ndx_contents = {}

        ndx_contents[chain_name] = [str(bead + 1) for bead in self.beads.keys()]

        ndx_contents["CHAIN"] = [str(bead + 1) for bead in self._chain_residues()]

        ndx_contents["RK"] = [str(bead + 1) for bead in self.cation_residues()]

        ndx_contents["FYW"] = [str(bead + 1) for bead in self.aromatic_residues()]

        return ndx_contents