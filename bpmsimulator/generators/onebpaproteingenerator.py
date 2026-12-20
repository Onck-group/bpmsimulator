# -*- coding: utf-8 -*-
"""
Factory methods for generating 1BPA protein descriptions from different sources.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import io
import copy
import bpmsimulator.generators.coordinategenerator as coordgen
from bpmsimulator.generators.bondmapgenerator import generate_onebpa_protein_bondmap
from bpmsimulator.classes.bond.bondmap import BondMap
from bpmsimulator.classes.molecule.domain.onebpadomain import OnebpaDomain
from bpmsimulator.classes.molecule.domain.onebpacationpidomain import OnebpaCationPiDomain
from bpmsimulator.classes.molecule.domain.foldedonebpacationpidomain import (
    FoldedOnebpaCationPiDomain,
)
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.molecule.onebpamultidomainprotein import OneBPAMultiDomainProtein
from bpmsimulator.classes.molecule.onebpamultidomaincationpiprotein import OneBPAMultiDomainCationPiProtein
from bpmsimulator.information import onebpadata, labeldata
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
from bpmsimulator.classes.potential.onebpa.onebpanonbondedpotential import (
    OnebpaNonbondedPotential,
)
from bpmsimulator.classes.potential.onebpa.onebpanonbondedcationpipotential import (
    OnebpaNonbondedCationPiPotential,
)
from bpmsimulator.classes.potential.label.labelbondedpotential import LabelBondedPotential
from bpmsimulator.classes.potential.label.labelanglepotential import LabelAnglePotential
from bpmsimulator.generators import ligandgenerator

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)


def create_potentials(**kwargs):
    """"""
    potentials = {
        "1BPABONDING": UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
        "1BPAANGULAR": OnebpaAnglePotential(),
        "1BPADIHEDRAL": OnebpaDihedralPotential(),
        "LABELBONDING": LabelBondedPotential(),
        "LABELANGULAR": LabelAnglePotential(),
    }
    protein_type = kwargs.get("protein_type")
    if protein_type == "1BPAcatpi":
        nonbonded_potential = OnebpaNonbondedCationPiPotential(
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
    else:
        nonbonded_potential = OnebpaNonbondedPotential(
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
        )
    potentials.update({"NONBONDED": nonbonded_potential})
    return potentials


DEFAULT_POTENTIALS_FOR_GROM = create_potentials(protein_type="1BPA")

DEFAULT_POTENTIALS_FOR_GROM_CATIONPI = create_potentials(protein_type="1BPAcatpi",  **onebpadata.V2_2_parameters)


def generate_protein_from_json_block(
    molecule_json,
    potentials,
    position_generator=coordgen.generate_bead_coil,
    index_start=0,
    protein_type="1BPA",
    **kwargs,
):
    """

    Parameters
    ----------
    molecule_json : TYPE
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    position_generator : TYPE, optional
        DESCRIPTION. The default is coordgen.generate_bead_coil.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.
    protein_type : TYPE, optional
        DESCRIPTION. The default is "1BPA".

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    # add logic here when extending JSON functionality to determine how to generate protein.
    name = molecule_json["mol_name"]
    bead_prefix = molecule_json.get("bead_prefix", "")
    prefix_residues = molecule_json.get("prefix_residues", [])
    if "sequence" in molecule_json.keys():
        residue_list = molecule_json["sequence"]
        LOGGER.info(f"protein type: {protein_type}")
        if not "labels" in molecule_json.keys():
            return generate_protein_from_residue_information(
                name,
                residue_list,
                potentials,
                position_generator=position_generator,
                index_start=index_start,
                protein_type=protein_type,
                bead_prefix=bead_prefix,
                prefix_residues=prefix_residues,
            )
        else:
            label_data = molecule_json["labels"]
            return generate_protein_from_residue_information_with_labels(
                name,
                residue_list,
                potentials,
                label_data,
                position_generator=position_generator,
                index_start=index_start,
                protein_type=protein_type,
                bead_prefix=bead_prefix,
                prefix_residues=prefix_residues,
            )
    elif "pdb_type" in molecule_json.keys():
        if molecule_json.get("pdb_type") == "atomic":
            atomic_pdb_contents = molecule_json["pdb_contents"]
            return generate_protein_from_atomic_structure(
                name, potentials, atomic_pdb_contents
            )
        elif molecule_json.get("pdb_type") == "CG":
            return generate_protein_from_cg_structure(
                name, potentials, molecule_json
                )


def generate_protein_from_cg_structure(name, potentials, molecule_json,
                                       constraint_distance=1.0,):
    """"""
    cg_pdb_contents = molecule_json["pdb_contents"]
    domain_data=molecule_json["domain_data"]
    #Read in pdb block of data to monomers, separated by domain.
    domain_monomers = cgpdbreader.parse_cg_pdb_file(
        io.StringIO(cg_pdb_contents), domain_data=domain_data,
        bead_prefix=molecule_json.get("bead_prefix", ""),
        prefix_residues=molecule_json.get("prefix_residues", []),
    )
    #create domain bondmaps, get domain connections from JSON.
    domains = {}
    domain_bondmaps = {}
    ignore_angles = []
    ignore_dihedrals = []
    for domain_name, domain_monomers in  domain_monomers.items():
        is_folded =domain_data[domain_name].get("is_folded",False)
        
        map_indexstart = domain_data[domain_name]["start"]-1
        domainbondmap = generate_onebpa_protein_bondmap(len(domain_monomers), index_start=map_indexstart)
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
        domains[domain_name] = domain
        domain_bondmaps[domain_name] = domainbondmap
    bondmap = BondMap(domainmaps=domain_bondmaps,
                      domain_connections=cgpdbreader.convert_domain_connections(molecule_json["domain_connections"]),
                      inter_domain_constraints=molecule_json.get("inter_domain_constraints",[]),
                      ignore_angles=molecule_json.get("ignore_angles",ignore_angles),
                      ignore_dihedrals=molecule_json.get("ignore_dihedrals",ignore_dihedrals))
    LOGGER.debug(f"Name: {name}, interdomain: {bondmap.inter_domain_constraints}")
    return OneBPAMultiDomainCationPiProtein(molecule_json["mol_name"],
                                            domains=domains,
                                            bondmap=bondmap,
                                            potentials=potentials,)


    

def generate_protein_from_atomic_structure(
    name,
    potentials,
    atomic_pdb_contents,
    cgaa_type="1BPAcatpi",
    index_start=0,
    constraint_distance=1.0,
):
    """"""

    atomic_data = atomicpdbreader.parse_atomic_pdb_file(
        io.StringIO(atomic_pdb_contents), molecule_type="protein"
    )
    base_list = atomic_data.residues.resnames.tolist()
    positions = coarsegrainer.coarse_grain_structure(atomic_data, model_type="1BPA")

    monomers = create_monomers(
        base_list, positions, index_start=index_start, folded=True
    )

    domainbondmap = generate_onebpa_protein_bondmap(len(monomers), index_start=index_start)
    bondmap = BondMap(domainmaps={name:domainbondmap}, domain_connections={})
    domain= FoldedOnebpaCationPiDomain(
        name,
        monomers=monomers,
        bondmap=domainbondmap,
        potentials=potentials,
        constraint_distance=constraint_distance,
    )
    
    return OneBPAMultiDomainCationPiProtein(
        name,
        domains={domain.name: domain},
        bondmap=bondmap,
        potentials=potentials,
        )


def generate_protein_from_residue_information(
    name,
    residue_list,
    potentials,
    position_generator=coordgen.generate_bead_coil,
    index_start=0,
    protein_type="1BPA",
    bead_prefix="",
    prefix_residues=None,
):
    """"""

    if protein_type == "1BPA":
        return generate_protein_from_residue_list(
            name, residue_list, potentials, position_generator, index_start=index_start,
            bead_prefix=bead_prefix, prefix_residues=prefix_residues,
        )
    elif protein_type == "1BPAcatpi":
        LOGGER.debug("Creating 1BPAcatpi molecule")
        return generate_cationpi_protein_from_residue_list(
            name, residue_list, potentials, position_generator, index_start=index_start,
            bead_prefix=bead_prefix, prefix_residues=prefix_residues,
        )

def generate_protein_from_residue_information_with_labels(
    name, residue_list, potentials, label_data,
    position_generator, index_start=0,
    protein_type="1BPAcatpi",
    bead_prefix="",
    prefix_residues=None,
):
    """"""
    coordinates = position_generator(len(residue_list))
    monomers = create_monomers(residue_list, coordinates, index_start=index_start,
                               bead_prefix=bead_prefix, prefix_residues=prefix_residues)
    domainbondmap = generate_onebpa_protein_bondmap(len(monomers), index_start=index_start)
    domain = OnebpaCationPiDomain(name, monomers, domainbondmap, potentials=potentials)
    
    # labels = create_labels(label_data, potentials)
    domainmaps={name:domainbondmap}
    domain_connections = {}
    # molecule_end = domain.bead_index_range["end"]
    # for label_name, label_positions in label_data.items():
    #     label = labels[label_name]
    #     for i, domain_connection in enumerate(label_positions):
    #         aligned_label = align_label(domain, label, potentials, domain_connection, molecule_end, domain_connections, label_copy=i)
    #         domains[f"{aligned_label.name}{i}"] = aligned_label
            
    #         molecule_end += len(aligned_label.beads)
    
    bondmap = BondMap(domainmaps=domainmaps,
                      domain_connections=domain_connections)
    
    return OneBPAMultiDomainCationPiProtein(
        name,
        domains={domain.name: domain},
        bondmap=bondmap,
        potentials=potentials,
        )

# def create_labels(label_data, potentials, ):
#     ""
#     return { ligandgenerator.generate_label_domain(label_name, potentials)  for label_name in label_data.keys()}

        
    
# def align_label(domain, label, potentials, domain_connection, molecule_end, domain_connections, label_copy=0):
#     """Align label with residue that is labeled.

#     TODO:
#         Extraction of domain connection position
#         Determine label-domain distance and vector

#     Parameters
#     ----------
#     domain : TYPE
#         DESCRIPTION.
#     label : TYPE
#         DESCRIPTION.
#     potentials : TYPE
#         DESCRIPTION.
#     domain_connection : TYPE
#         DESCRIPTION.
#     molecule_end : TYPE
#         DESCRIPTION.
#     domain_connections : TYPE
#         DESCRIPTION.
#     label_copy : TYPE, optional
#         DESCRIPTION. The default is 0.

#     Returns
#     -------
#     aligned_label : TYPE
#         DESCRIPTION.

#     """
    
    
#     domain.beads[domain_connection].position_generator
    
#     aligned_label = aligned_label.create_copy(
#         bead_id_start=molecule_end+1,
#         potentials=potentials,
#     )
#     add_domain_connection(domain_connections, domain_connection, domain, aligned_label)
#     return aligned_label

        

def generate_cationpi_protein_from_residue_list(
    name, residue_list, potentials, position_generator, index_start=0,
    bead_prefix="", prefix_residues=None,
):
    """Generate 1BPA-cationpi protein from residue sequence.

    Parameters
    ----------
    name : TYPE
        DESCRIPTION.
    residue_list : TYPE
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    position_generator : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.
    bead_prefix : str, optional
        Molecule-specific bead prefix. The default is "".
    prefix_residues : list, optional
        Residue letters to prefix. The default is None.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    coordinates = position_generator(len(residue_list))
    monomers = create_monomers(residue_list, coordinates, index_start=index_start,
                               bead_prefix=bead_prefix, prefix_residues=prefix_residues)
    domainbondmap = generate_onebpa_protein_bondmap(len(monomers), index_start=index_start)
    bondmap = BondMap(domainmaps={name:domainbondmap}, domain_connections={})
    domain = OnebpaCationPiDomain(name, monomers, domainbondmap, potentials=potentials)
    return OneBPAMultiDomainCationPiProtein(
        name,
        domains={domain.name: domain},
        bondmap=bondmap,
        potentials=potentials,
        )

def generate_protein_from_residue_list(
    name, residue_list, potentials, position_generator, index_start=0,
    bead_prefix="", prefix_residues=None,
):
    """Generate 1BPA protein from residue sequence.

    Parameters
    ----------
    name : TYPE
        DESCRIPTION.
    residue_list : TYPE
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    position_generator : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    coordinates = position_generator(len(residue_list))
    monomers = create_monomers(residue_list, coordinates, index_start=index_start,
                               bead_prefix=bead_prefix, prefix_residues=prefix_residues)
    domainbondmap = generate_onebpa_protein_bondmap(len(monomers), index_start=index_start)
    bondmap = BondMap(domainmaps={name:domainbondmap}, domain_connections={})
    domain = OnebpaDomain(name, monomers, domainbondmap, potentials=potentials)
    return OneBPAMultiDomainProtein(
        name,
        domains={domain.name: domain},
        bondmap=bondmap,
        potentials=potentials,
        )


def create_monomers(residue_list, positions, index_start=0, folded=False,
                    bead_prefix="", prefix_residues=None):
    """

    Parameters
    ----------
    residue_list : TYPE
        DESCRIPTION.
    positions : TYPE
        DESCRIPTION.
    index_start : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    monomers : TYPE
        DESCRIPTION.

    """
    monomers = {}

    for index, residue in enumerate(residue_list, start=index_start):
        monomer = OnebpaMonomer(
            residue, positions[index-index_start], index, index + 1, folded=folded,
            bead_prefix=bead_prefix,
            prefix_residues=prefix_residues if prefix_residues is not None else [],
        )
        monomers[monomer.monomer_id] = monomer
    return monomers
