# -*- coding: utf-8 -*-
"""
Assumble multiple molecules in one molecule.
This class assembles multiple molecules and attaches them by a linker object
This class is originally developed for modelling Proteoglycans, but it was 
tried to keep it general enough to be used for other molecules as well.

:Authors:
    Saber Shakibi <sbr-shakibi>
"""

import logging
import textwrap


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


def linked_molecules_to_pdb(molecule_list,linker,merged_molecule_name):
    """This method reads a list of molecule objects and connects them using
    a linker object
    
    inputs
    ---------
    molecule_list: a list of molecules
    
    linker: a linker object
    
    output
    ---------
    pdb file of the linked system
    
    """

    pdb_contents = """TITLE     {:s}

""".format(
        merged_molecule_name
    )
    beads_section=""
    bonds_section=""
    for molecule in molecule_list:
        beads_section += molecule.beads_to_pdb() + "\n"
        bonds_section += molecule.bonds_to_pdb() + "\n"
    if linker.bonding_pairs is not None:
        for bonds in linker.bonding_pairs:
            bonds_section += "{:6s}{:5d}{:5d}\n".format("CONECT", bonds[0]+1, bonds[1]+1)
    pdb_contents += beads_section + bonds_section + "ENDMDL\n"
    
    filename=merged_molecule_name+".pdb"
    with open(filename, "w") as out_file:
        out_file.write(pdb_contents)
    return 0

def linked_molecules_to_itp(molecule_list,linker,merged_molecule_name):
    """This method reads a list of molecule objects and connects them using
    a linker object
    
    inputs
    ---------
    molecule_list: a list of molecules
    
    linker: a linker object
    
    output
    ---------
    itp file of the linked system
    
    """
    
    monomer_itp_block=""
    bond_itp_block=""
    constraint_itp_block=""
    angle_itp_block =""
    dihedral_itp_block =""
    vsite_itp_block =""
    
    for molecule in molecule_list:
        monomer_itp_block += molecule.monomers_to_itp() + "\n"
        bond_itp_block += molecule.bonds_to_itp() + "\n"
        angle_itp_block += molecule.angles_to_itp() + "\n"
        dihedral_itp_block += molecule.dihedrals_to_itp() + "\n"
        try:
            vsite_itp_block += molecule.vsites_to_itp() + "\n"
        except AttributeError:
            pass
        try:
            constraint_itp_block += molecule.constraints_to_itp() + "\n"
        except AttributeError:
            pass
            
    for i in range(0,len(linker.bonding_pairs)):
        bonds=linker.bonding_pairs[i]
        bond_itp_block += "{:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f}\n".format(
            bonds[0]+1, bonds[1]+1,1,
            linker.bond_potentials[i].constants["b0"].value_in_unit(linker.bond_potentials[i].constants["b0"].unit),
            linker.bond_potentials[i].constants["kb"].value_in_unit(linker.bond_potentials[i].constants["kb"].unit)
            )
        
    for i in range(0,len(linker.angular_trios)):
        angles=linker.angular_trios[i]
        angle_itp_block += "{:d} \t {:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f}\n".format(
            angles[0]+1, angles[1]+1, angles[2]+1,linker.angle_potentials[i].function_type,
            linker.angle_potentials[i].constants["theta0"],linker.angle_potentials[i].constants["ka"])
        
    for i in range(0,len(linker.dihedral_quartets)):
        dihedrals=linker.dihedral_quartets[i]
        dihedral_itp_block += "{:d} \t {:d} \t {:d} \t {:d} \t {:d} \t {:.3f} \t {:.3f} \t {:d}\n".format(
            dihedrals[0]+1, dihedrals[1]+1, dihedrals[2]+1, dihedrals[3]+1,linker.dihedral_potentials[i].function_type,
            linker.dihedral_potentials[i].constants["phi0"],linker.dihedral_potentials[i].constants["kd"],
            linker.dihedral_potentials[i].multiplicity)
        
    name= merged_molecule_name
    nrexcl=3

    itp_contents = f"""[ moleculetype ]
; Name      nrexcl
{name}	    {nrexcl}

[ atoms ]
; nr type resnr residue atom cgnr
{monomer_itp_block:s}

[ bonds ]
; i \t j \t funct \t c0 \t c1
{bond_itp_block:s}; Bonded Network for folded domains (if present)
{constraint_itp_block:s}

[ angles ]
; ai \t aj \t ak \t funct \t table_number \t k(kJ/mol)
{angle_itp_block:s}

[ dihedrals ]
; ai \t aj \t ak \t al \t funct \t table_number \t k(kJ/mol)
{dihedral_itp_block:s}

[ virtual_sites2 ]
; ai \t aj \t ak \t func \t a
{vsite_itp_block:s}

"""

    filename=merged_molecule_name+".itp"
    with open(filename, "w") as out_file:
        out_file.write(itp_contents)
    return 0

def linked_molecules_to_ndx(molecule_list,merged_molecule_name):
    """This method  combines the index file information of different molecules
    groups with the same names are merged.
    
    inputs
    ---------
    molecule_list: a list of molecules
        
    output
    ---------
    index file of the linked system
    
    """
    ndx_contents = ""

    merged_ndx_dict = {}
    for molecule in molecule_list:
        for group_name, indices in molecule.to_ndx().items():
            if group_name in merged_ndx_dict.keys():
                merged_ndx_dict[group_name].extend(indices)
            else:
                merged_ndx_dict[group_name] = indices

    system_indices = []
    for molecule in molecule_list:
        system_indices.extend([str(bead + 1) for bead in molecule.beads.keys()])
    merged_ndx_dict["SYSTEM"] = system_indices


    for group_name, indices in merged_ndx_dict.items():
        ndx_contents += "\n[{}]\n".format(group_name)
        ndx_contents += textwrap.fill("\t".join(indices)) + "\n"


    filename=merged_molecule_name+".ndx"
    with open(filename, "w") as out_file:
        out_file.write(ndx_contents)
    return 0
