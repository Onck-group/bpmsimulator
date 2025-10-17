# -*- coding: utf-8 -*-
"""
Script for methods for CCG structure building. 

Abstraction of methods developed by Xenia Knoop during her bachelors project.

:Authors:
    Mark Driver <mdd31>
    Xenia Knoop <xeniaknoop>
"""


import logging
import pandas as pd
import math
import numpy as np
from bpmsimulator.utils import coarsegrainer, geometryutils
from bpmsimulator.io import atomicpdbreader, biomoleculewriter
from bpmsimulator.information.aainformation import RES_LIB
import bpmsimulator.information.aainformation as residueinf
from bpmsimulator.utils.pdbutils import hybrid36_serial


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)


def extract_folded_domain_data(pdbfilename, pdb_residue_range, segid="A", sequence_range=None):
    """
    

    Parameters
    ----------
    pdbfilename : TYPE
        DESCRIPTION.
    residue_range : tuple
        First and last residue position between which to select.
    sequence_range: tuple, optional
        First and last resiude position in the final structure. This is required
        if the domain is in a separate pdbfile (i.e. the pdb is for the single domain).
    
    Returns
    -------
    None.

    """
    atomic_data = atomicpdbreader.parse_atomic_pdb_file(
        pdbfilename, molecule_type="protein",
        segid=segid,
        ion_resnames=["MG", "NA", "K", "CO", "GOL", "MES"],
    )
    
    #Extract residues of interest using range specifier
    atomic_data_sel = atomic_data.select_atoms(f"resid {pdb_residue_range[0]}:{pdb_residue_range[1]}")
    #Get res types, ID and CG positions for subset
    residue_type_list = atomic_data_sel.residues.resnames.tolist()
    residue_id_list = atomic_data_sel.residues.resids # get ID
    positions = coarsegrainer.coarse_grain_structure(atomic_data_sel, model_type="1BPA")
    #convert /agg data into 1 object/data tpye?
    sequence_ids = list(range(pdb_residue_range[0],pdb_residue_range[1]+1)) if sequence_range is None else list(range(sequence_range[0],sequence_range[1]+1))
    dframe = pd.DataFrame(data=[residue_type_list,sequence_ids,positions],
                        index=["Resname", "ResID", "Position"],
                        columns=sequence_ids).T
    dframe["Folded"] = True
    dframe["ResID"] = dframe["ResID"].astype(np.int64)
    return dframe

def domain_com(positions):
    ""
        
    return positions.mean()


def growth_direction(domain_COM, last_bead):
    ""
    
    dis = last_bead-domain_COM
    norm = math.sqrt(dis[0]**2+dis[1]**2+dis[2]**2)
     
    return dis/norm


def create_idr_chain_pos(start_position, growth_direction, n_beads, extra_domain=True):
    ""
    
    growth_vec = math.sqrt(3.8)*growth_direction
    if not extra_domain:
        pos_list = [start_position+growth_vec*(i+1)for i in range(n_beads)]
        
    else:
        pos_list = [start_position+growth_vec*(i+1)for i in range(n_beads+1)]
        
    return pos_list


def get_domain_vector(domain_COM, anchor_bead):
    """

    Parameters
    ----------
    domain_COM : np.array
        Centre of mass position for the domain.
    anchor_bead : np.array
        Position for the bead in the domain that will be used to anchor the 
        next domain. This is typically the terminal residue in the domain.

    Returns
    -------
    np.array
        Domain vector.

    """
    
    dis = (anchor_bead-domain_COM)
    norm = math.sqrt(dis[0]**2+dis[1]**2+dis[2]**2)
        
    return dis/norm



def get_domain_rotation_angle(growth_direction, domain_vector):
    ""

    return np.arccos(np.dot(growth_direction/np.sqrt(np.dot(growth_direction, growth_direction)), domain_vector/np.sqrt(np.dot(domain_vector, domain_vector))))

def translate_domain(domain_translation_vector,domain_positions, index_range):
    ""
    
    return [domain_positions[i]+domain_translation_vector for i in range(index_range[0], index_range[1])]

def rotate_domain(rotation_matrix,domain_positions, index_range):
    ""
    
    return [np.dot(rotation_matrix, domain_positions[i]) for i in range(index_range[0], index_range[1])]



def write_pdb(molecule_data, filename,title="CHAIN", model=1):
    
    
    """Write PDB file for given structural information.
    

    Parameters
    ----------
    molecule_data : TYPE
        DESCRIPTION.
    filename : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    
    pdb_contents = """TITLE     {:s}
MODEL        {:d}
""".format(
        title,
        model,
    )
    
    pdb_contents += convert_to_pdb(molecule_data)
    pdb_contents += "ENDMDL\n"
    with open(filename, "w") as out_file:
        out_file.write(pdb_contents)
    return 0
    
def convert_to_pdb(molecule_data):
    ""
    bead_data = molecule_data.apply(convert_row_to_pdb,axis=1)
    pdb_contents = """{:s}
{:s}
TER
""".format(
            "\n".join(bead_data.values), ""
        )
    return pdb_contents


def convert_row_to_pdb(residue_data):
    
    """Output PDB atom information for monomer unit positions.

    Based on https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html

    Returns
    -------
    TYPE
        DESCRIPTION.

    """

    information_list = [
        "ATOM",
        residue_data["ResID"],# res number
        get_atom_name(residue_data),
        "",
        residue_data["Resname"],
        residue_data["chainID"],
        residue_data["ResID"],
        
        "",
        residue_data["Position"][0],
        residue_data["Position"][1],
        residue_data["Position"][2],
        1.00,
        0.00,
    ]
    information_list = list(information_list)
    information_list[1] = hybrid36_serial(int(information_list[1]), 5)

    return "{:6s}{:>5s} {:^4s}{:1s}{:3s} {:1s}{:4d}{:1s}   {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}".format(
        *information_list
    )
        
def get_atom_name(residue_data):
    ""
          
    if residue_data["Folded"]:
        return f"F{residueinf.AA_LIB[residue_data['Resname']]}"
        
    else:
        return residueinf.AA_LIB[residue_data["Resname"]]
            

