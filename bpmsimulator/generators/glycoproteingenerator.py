# -*- coding: utf-8 -*-
"""
Factory methods for generating 1BPA protein descriptions from different sources.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import io
from bpmsimulator.generators.bondmapgenerator import (
    generate_onebpa_protein_bondmap, generate_1bps_bondmap
)
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.domain.onebpacationpidomain import OnebpaCationPiDomain
from bpmsimulator.classes.molecule.domain.foldedonebpacationpidomain import (
    FoldedOnebpaCationPiDomain,
)
from bpmsimulator.classes.molecule.domain.onebpsdomain import OnebpsDomain, OneBPSBondedPotential, OneBPSAnglePotential, OneBPSDihedralPotential
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.monomer.onebpsmonomer import OnebpsMonomer
from bpmsimulator.classes.molecule.onebpamultidomaincationpiglycoprotein import OneBPAMultiDomainCationPiGlycoProtein
import bpmsimulator.information.onebpadata as onebpadata
from bpmsimulator.utils import coarsegrainer
from bpmsimulator.io import atomicpdbreader, cgpdbreader
from bpmsimulator.classes.potential.uniformharmonicbondpotential import (
    UniformHarmonicBondPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import (
    OnebpaAnglePotential,
)
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import (
    OnebpaDihedralPotential,
)
from bpmsimulator.classes.potential.nonbonded_1bpa_3bpn_potential import (
    Nonbonded1BPA3BPNPotential,
)

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)



def create_potentials(**kwargs):
    """"""
    potentials = {
        "1BPABONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
        "1BPAANGULAR": OnebpaAnglePotential(),
        "1BPADIHEDRAL": OnebpaDihedralPotential(),
        "1BPSBONDING": OneBPSBondedPotential(),
        "1BPSANGULAR": OneBPSAnglePotential(),
        "1BPSDIHEDRAL": OneBPSDihedralPotential(),
    }
    protein_type = kwargs.get("protein_type", "1BPAcatpi")
    if protein_type == "1BPAcatpi":
        nonbonded_potential = Nonbonded1BPA3BPNPotential(
            kwargs.get("ion_concentration", 150),
            kwargs.get("temperature", 300),
            hydrophobicities=kwargs.get("hydrophobicities"),
            charges=kwargs.get("charges"),
            repulsions=kwargs.get("repulsions"),
            alpha=kwargs.get("alpha"),
            hydrophobic_strength=kwargs.get("hydrophobic_strength"),
            electrostatic_pairs=kwargs.get("electrostatic_pairs", False),
            electrostatic_interactions=kwargs.get("electrostatic_interactions"),
            nonbonded_pairs=kwargs.get("nonbonded_pairs", False),
            nonbonded_interactions=kwargs.get("nonbonded_interactions"),
            catpi=kwargs.get("catpi"),
            r_catpi=kwargs.get("r_catpi"),
        )
    potentials.update({"NONBONDED": nonbonded_potential})
    return potentials

def generate_glycoprotein_from_json_block(
    molecule_json,
    potentials,
    index_start=0,
    protein_type="1BPAcatpi",
    **kwargs,
):
    ""
    name = molecule_json["mol_name"]
    if "pdb_type" in molecule_json.keys():
        if molecule_json.get("pdb_type") == "CG":
            return generate_glycoprotein_from_cg_structure(
                name, potentials, molecule_json
                )


def generate_glycoprotein_from_cg_structure(name, potentials, molecule_json,
                                       constraint_distance=1.0,):
    """"""
    cg_pdb_contents = molecule_json["pdb_contents"]
    domain_data=molecule_json["domain_data"]
    #Read in pdb block of data to monomers, separated by domain.
    domain_monomers = cgpdbreader.parse_cg_pdb_file(
        io.StringIO(cg_pdb_contents), domain_data=domain_data
    )
    #create domain bondmaps, get domain connections from JSON.
    domains = {}
    domain_bondmaps = {}
    ignore_angles = []
    ignore_dihedrals = []
    for domain_name, domain_monomers in  domain_monomers.items():
        is_folded =domain_data[domain_name].get("is_folded",False)
        domain_type = domain_data[domain_name].get("domain_type","protein")
        monomer_indexstart = domain_data[domain_name]["start"]-1
        bead_indexstart = domain_monomers[monomer_indexstart].beads[0].id
        if domain_type == "protein":
            
            domainbondmap = generate_onebpa_protein_bondmap(len(domain_monomers), index_start=bead_indexstart)
            if is_folded:
                domain = FoldedOnebpaCationPiDomain(domain_name,
                                                    monomers=domain_monomers,
                                                    bondmap=domainbondmap,
                                                    potentials=potentials,
                                                    chain_id=domain_data[domain_name]["segid"],
                                                    constraint_distance=constraint_distance,)
                ignore_angles.append(domain_name)
                ignore_dihedrals.append(domain_name)
            else:
                domain = OnebpaCationPiDomain(domain_name,
                                              monomers=domain_monomers,
                                              bondmap=domainbondmap,
                                              potentials=potentials,
                                              chain_id=domain_data[domain_name]["segid"],)
        elif domain_type == "saccharide":
            domainbondmap = generate_1bps_bondmap(len(domain_monomers), index_start=bead_indexstart)
            domain = OnebpsDomain(domain_name,
                                  monomers=domain_monomers,bondmap=domainbondmap,
                                  potentials=potentials,
                                  chain_id=domain_data[domain_name]["segid"],)
        else:
            domainbondmap = None
            domain = None
        domains[domain_name] = domain
        domain_bondmaps[domain_name] = domainbondmap
    bondmap = BondMap(domainmaps=domain_bondmaps,
                      domain_connections=cgpdbreader.convert_domain_connections(molecule_json["domain_connections"]),
                      ignore_angles=molecule_json.get("ignore_angles",ignore_angles),
                      ignore_dihedrals=molecule_json.get("ignore_dihedrals",ignore_dihedrals))
    return OneBPAMultiDomainCationPiGlycoProtein(molecule_json["mol_name"],
                                            domains=domains,
                                            bondmap=bondmap,
                                            potentials=potentials,)


