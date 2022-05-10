# -*- coding: utf-8 -*-
"""
Folded Nucleic acid class.

:Authors:
    Mark Driver <mdd31>
    Martijn Feenstra <>
"""


import logging
import copy
from bpmsimulator.generators.bondmapgenerator import generate_threespn_na_bondmap
from bpmsimulator.classes.molecule.threebpnnucleicacid import ThreeBPNNucleicAcid

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class FoldedThreeBPNNucleicAcid(ThreeBPNNucleicAcid):
    """Class for folded 3BPN nucleic acid structure.
    
    """
    
    def translate(self, translation_vector):
        ""
        translated_monomers = {monomer_id: monomer.translate(translation_vector) for monomer_id, monomer in self.monomers.items()}
        return FoldedThreeBPNNucleicAcid(self.name, monomers=translated_monomers,
                             bondmap=self.bondmap,potentials=self.potentials,
                             update_potential_values=False)
    
    def rotate(self, rotation_matrix):
        ""
        rotated_monomers = {monomer_id: monomer.rotate(rotation_matrix) for monomer_id, monomer in self.monomers.items()}
        return FoldedThreeBPNNucleicAcid(self.name, monomers=rotated_monomers,
                                   bondmap=self.bondmap,potentials=self.potentials,
                                   update_potential_values=False)
        
    def create_copy(self, monomer_id_start=None, bead_id_start=None, chain_id=None, molecule_id=None,
                    potentials=None):
        ""
        new_monomers = {}
        if bead_id_start is None:
            bead_id_start = self.bead_index_range["start"]
        if monomer_id_start is None:
            monomer_id_start = min(self.monomers.keys())
        if chain_id is None:
            chain_id = self._chain_id
        if molecule_id is None:
            molecule_id = self.molecule_id
        LOGGER.debug("Bead ID start: %d Monmer ID start: %d Chain ID: %d Molecule ID: %d", bead_id_start, monomer_id_start,chain_id, molecule_id)
        
        for position, old_monomer_id in enumerate(sorted(self.monomers.keys())):
            new_monomer_id = monomer_id_start+position
            monomer_bead_id_start = bead_id_start +3*position
            LOGGER.info("new monomer id: %d new bead start: %d", new_monomer_id, bead_id_start)
            new_monomers[new_monomer_id] = self.monomers[old_monomer_id].create_copy(new_monomer_id, chain_id, monomer_bead_id_start)
        phosphate_start = False if len(new_monomers[monomer_id_start].beads) == 2 else True
        new_bondmap = generate_threespn_na_bondmap(len(self.monomers), index_start=bead_id_start,
                                                   phosphate_start=phosphate_start)
        LOGGER.info("new bondmap: %s", new_bondmap.bondmap.adj)
        
        return FoldedThreeBPNNucleicAcid(self.name, monomers=new_monomers, bondmap=new_bondmap,
                             potentials=potentials,chain_id=chain_id, molecule_id=molecule_id)
    
    
    def to_itp(self, name, nrexcl=2):
        ""
        # TODO: update to include constraints block.
        if "NONBONDED" in self.potentials.keys():
            if self.potentials["NONBONDED"]._onebpa:
                nrexcl=3
        if self.bead_index_range["start"] ==0:
            monomer_itp_block = self.monomers_to_itp()
            bond_itp_block = self.bonds_to_itp()
            angle_itp_block = self.angles_to_itp()
            base_stacking_itp_block = self.base_stacking_to_itp()
            base_stacking_exclusions_itp_block = self.base_stacking_exclusions_to_itp()
            itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name:s}	    {nrexcl:d}

[ atoms ]
; nr type resnr residue atom cgnr
{monomer_itp_block:s}

[ bonds ]
; i  j funct   c0       c1
{bond_itp_block:s}

[ angles ]
; ai    aj    ak     funct  table_number  k(kJ/mol)
{angle_itp_block:s}


[pairs]
; i j type V W
{base_stacking_itp_block:s}

[exclusions]
;i j
{base_stacking_exclusions_itp_block:s}

"""
            return itp_contents
        else:
            mol_zero_beadindex = self.create_copy(bead_id_start=0, potentials=copy.deepcopy(self.potentials))
            return mol_zero_beadindex.to_itp(name, nrexcl=nrexcl)

    