# -*- coding: utf-8 -*-
"""
Assembler for running LLPS calculations on a multiple molecules.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import copy
import numpy as np
import random
import bpmsimulator.io.jsoninputreader as jsoninputreader
from bpmsimulator.classes.system.multimoleculesystem import MultiMoleculeSystem
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
import bpmsimulator.generators.nucleicacidgenerator as nucacidgen
from bpmsimulator.generators.onebpaproteingenerator import DEFAULT_POTENTIALS_FOR_GROM, DEFAULT_POTENTIALS_FOR_GROM_CATIONPI
from bpmsimulator.generators.nucleicacidgenerator import DEFAULT_POTENTIALS_FOR_GROM_3BPN
import bpmsimulator.classes.potential as potential
import bpmsimulator.generators.moleculearraygenerator as molarraygen
import bpmsimulator.generators.coordinategenerator as coordgen
import bpmsimulator.information.onebpadata as onebpadata



logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

def create_potentials(protein_type,**kwargs):
    ""
    
    potentials = {
        "1BPABONDING":potential.onebpa.UniformHarmonicBondPotential(onebpadata.K_b,onebpadata.bl),
        "1BPAANGULAR":potential.onebpa.OnebpaAnglePotential(),
        "1BPADIHEDRAL": potential.onebpa.OnebpaDihedralPotential(),
        "3BPNBONDING":potential.threebpn.ThreebpnBondedPotential(),
        "3BPNANGULAR":potential.threebpn.ThreeBPNAnglePotential(),
        }
    cation_pi= True if protein_type =="1BPAcatpi" else False
    nonbonded_potential = potential.Nonbonded1BPA3BPNPotential(kwargs.get("ion_concentration",150), kwargs.get("temperature",300),
                                                               cation_pi=cation_pi,
                                                               hydrophobicities=kwargs.get("hydrophobicities"),
                                                               charges=kwargs.get("charges"),
                                                               repulsions=kwargs.get("repulsions"),
                 alpha=kwargs.get("alpha"), hydrophobic_strength=kwargs.get("hydrophobic_strength"),
                 electrostatic_pairs=kwargs.get("electrostatic_pairs", False),
                 electrostatic_interactions=kwargs.get("electrostatic_interactions"),
                 nonbonded_pairs=kwargs.get("nonbonded_pairs",False),
                 nonbonded_interactions=kwargs.get("nonbonded_interactions"),
                 catpi=kwargs.get("catpi"),
                 nucleotide_catpi=kwargs.get("nucleotide_catpi",False),
                 r_catpi=kwargs.get("r_catpi"))
    potentials.update({"NONBONDED":nonbonded_potential})
    return potentials

DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA_CATIONPI = create_potentials("1BPAcatpi")

DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA = create_potentials("1BPA")

def create_multimolecule_gromacs_data(molecule_information, potentials, **kwargs):
    ""
    LOGGER.debug(f"kwargs: {kwargs}")
    
    if kwargs.get("input_type","dict")=="JSON":
        system = create_multimolecule_system_from_json(molecule_information, potentials, **kwargs)
    else:
        potentials = determine_potentials(molecule_information, potentials, **kwargs)
        system = create_multimolecule_system_from_dict(molecule_information, potentials, **kwargs)
    LOGGER.debug(f"System mol types: {system._molecule_types()}")
    gromacs_files = system.get_gromacs_simulation_data(kwargs.pop("nonbonded_filename", "nonbondedtable.xvg"), **kwargs)
    
    protein_information_files = system.get_filename_data(**kwargs)
    return {**gromacs_files,
            'system': system,
            'system_inf_files':protein_information_files,
            }

def determine_potentials(molecule_information, potentials, **kwargs):
    ""
    if potentials is None and kwargs.get("input_type", "dict") == "dict":
        protein_type = kwargs.get("protein_type", "1BPA")
        if "proteins" in molecule_information.keys() and "nucleic_acids" in molecule_information.keys():
            if protein_type =="1BPAcatpi":
                potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA_CATIONPI)
            else:
                potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA)
        elif "proteins" in molecule_information.keys():
            if protein_type =="1BPAcatpi":
                potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_CATIONPI)
            else:
                potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM)
        elif "nucleic_acids" in molecule_information.keys():
            potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_3BPN)
        else:
            
            if protein_type =="1BPAcatpi":
                potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA_CATIONPI)
            else:
                potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA)
    elif potentials is None and kwargs.get("input_type", "dict") == "JSON":
        protein_type = kwargs.get("protein_type", "1BPA")
        if protein_type =="1BPAcatpi":
            potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA_CATIONPI)
        else:
            potentials = copy.deepcopy(DEFAULT_POTENTIALS_FOR_GROM_3BPN_1BPA)
    return potentials


    

def create_multimolecule_system_from_dict(molecule_information, potentials, **kwargs):
    ""
    #TODO update default mdp files.
    sim_type = kwargs.pop("sim_type", "DROPLET")
    if kwargs.get("protein_type", "1BPA") == "1BPAcatpi":
        if sim_type == "DROPLET":
            DEFAULT_MDP_FILES = onebpadata.get_cationpi_droplet_mdp_filenames()
        elif sim_type == "SLAB":
            DEFAULT_MDP_FILES = onebpadata.get_cationpi_slab_mdp_filenames()
    else:
        if sim_type == "DROPLET":
            DEFAULT_MDP_FILES = onebpadata.get_droplet_mdp_filenames()
        elif sim_type == "SLAB":
            DEFAULT_MDP_FILES = onebpadata.get_slab_mdp_filenames()
    mdp_files = kwargs.pop("mdpfiles", DEFAULT_MDP_FILES)
    molecules, starting_box_dimensions = generate_molecule_array_from_files(molecule_information,
                                                                             copy.deepcopy(potentials),
                                                                             **kwargs)
    

    system =  create_multimolecule_system(molecules, potentials, starting_box_dimensions,
                                        mdp_files, sim_type, **kwargs)
    calculate_secondary_periodic_box_size(system, **kwargs)
    return system

def create_multimolecule_system_from_json(json_filename, potentials, **kwargs):
    ""
    system_json = jsoninputreader.read_json_file(json_filename)
    kwargs.update(get_gc_models_from_json(system_json, **kwargs))
    
    molecule_information = extract_molecules_from_system_json(system_json)
    potentials = determine_potentials(molecule_information, potentials, **kwargs)
    sim_type = kwargs.pop("sim_type", "DROPLET")
    if kwargs.get("protein_type", "1BPA") == "1BPAcatpi":
        if sim_type == "DROPLET":
            DEFAULT_MDP_FILES = onebpadata.get_cationpi_droplet_mdp_filenames()
        elif sim_type == "SLAB":
            DEFAULT_MDP_FILES = onebpadata.get_cationpi_slab_mdp_filenames()
    else:
        if sim_type == "DROPLET":
            DEFAULT_MDP_FILES = onebpadata.get_droplet_mdp_filenames()
        elif sim_type == "SLAB":
            DEFAULT_MDP_FILES = onebpadata.get_slab_mdp_filenames()
    mdp_files = kwargs.pop("mdpfiles", DEFAULT_MDP_FILES)
    
    
    molecules, starting_box_dimensions = generate_molecule_array_from_json(molecule_information,
                                                                             copy.deepcopy(potentials),
                                                                             **kwargs)

    system = create_multimolecule_system(molecules, potentials, starting_box_dimensions,
                                        mdp_files, sim_type,  **kwargs)
    kwargs.update(get_concentration_information(system_json))
    calculate_secondary_periodic_box_size(system, **kwargs)
    return system

def calculate_secondary_periodic_box_size(system, **kwargs):
    ""
    target_conc = kwargs.get("target_conc",200.0)
    conc_type = kwargs.get("conc_type", "molecule")
    target_species = kwargs.get("target_species", "ALL_MOLECULES")
    scale_factor = kwargs.get("scale_factor", 10)
    if conc_type == "molecule":
        if target_species == "ALL_MOLECULES":
            n_species = system.number_of_molecules
        elif target_species in system.molecule_frequency.keys():
            n_species = system.molecule_frequency[target_species]
        else:
            raise KeyError(f"The species specified is not in the system: {target_species}, actual species: {system.molecule_frequency.keys()}")
            
    elif conc_type == "bead":
        n_species = system.number_of_beads
    
    system.periodic_boundaryconditions.set_secondary_pbcs(n_species=n_species,
                                                           target_conc=target_conc,
                                                           scale_factor=scale_factor)


def extract_molecules_from_system_json(system_json):
    ""
    return system_json["molecules"]
    


def get_gc_models_from_json(system_json, **kwargs):
    ""
    protein_type = kwargs.get("protein_type", system_json["cg_models"].get("protein", "1BPA"))
    cgna_type = kwargs.get("cgna_type", system_json["cg_models"].get("nucleic_acid", "3BPN"))
    return {"cgna_type": cgna_type,
            "protein_type": protein_type}

def get_concentration_information(system_json):
    ""
    concentration_information = {}
    for entry in ["target_conc", "conc_type", "target_species", "scale_factor"]:
        if entry in system_json.keys():
            concentration_information[entry] = system_json[entry]
    return concentration_information

def create_multimolecule_system(molecules,potentials, starting_box_dimensions, mdp_files,
                                sim_type, **kwargs):
    ""
    if sim_type.lower()=="droplet":
        #Addtional box padding in Angstroms in required if system is small, to
        # ensure sufficient padding to avoid overlap in PBC for self interactions.
        if starting_box_dimensions[0] < 100.0:
            periodic_box_length = starting_box_dimensions[0] +kwargs.get("box_padding", 80.0)
        else:
            periodic_box_length = starting_box_dimensions[0]
    
        return MultiMoleculeSystem.from_box_length(potentials=potentials,
                                                   molecules=molecules,
                                                   box_length=periodic_box_length,
                                                   mdp_files=mdp_files,
                                                   sim_type=sim_type
                                                   )
    elif sim_type.lower()=="slab":
        for i, box_dim in enumerate(starting_box_dimensions):
            starting_box_dimensions[i] = box_dim +kwargs.get("box_padding", 80.0) if box_dim  < 100.0 else box_dim
        return MultiMoleculeSystem.from_initial_boundaries(potentials=potentials,
                                                   molecules=molecules,
                                                   box_lengths=starting_box_dimensions,
                                                   mdp_files=mdp_files,
                                                   sim_type=sim_type
                                                   )
    else:
        #Addtional box padding in Angstroms in required if system is small, to
        # ensure sufficient padding to avoid overlap in PBC for self interactions.
        if starting_box_dimensions[0] < 100.0:
            periodic_box_length = starting_box_dimensions[0] +kwargs.get("box_padding", 80.0)
        else:
            periodic_box_length = starting_box_dimensions[0]
    
        return MultiMoleculeSystem.from_box_length(potentials=potentials,
                                                   molecules=molecules,
                                                   box_length=periodic_box_length,
                                                   mdp_files=mdp_files,
                                                   sim_type=sim_type
                                                   )

def generate_molecule_array_from_json(molecule_json, potential_copy, **kwargs):
    ""
    padding = kwargs.pop("padding", 6.0) #in angstroms
    random_ordering = kwargs.pop("random_ordering", False)
    grid_type = kwargs.pop("grid_type", "cubic")
    molecule_data, n_molecules = create_molecules_json(molecule_json, potential_copy, **kwargs)
    
    return generate_molecule_array(molecule_data, n_molecules, padding,
                                   random_ordering=random_ordering,
                                   grid_type=grid_type, **kwargs)

    

def generate_molecule_array_from_files(molecule_information, potentials_copy, **kwargs):
    ""
    padding = kwargs.pop("padding", 6.0) #in angstroms
    random_ordering = kwargs.pop("random_ordering", False)
    grid_type = kwargs.pop("grid_type", "cubic")
    molecule_data, n_molecules = create_molecules(molecule_information, potentials_copy, **kwargs)
    
    return generate_molecule_array(molecule_data, n_molecules, padding,
                                   random_ordering=random_ordering,
                                   grid_type=grid_type, **kwargs)

    

def generate_molecule_array(molecule_data, n_molecules, padding, 
                            random_ordering=False,grid_type="cubic", **kwargs):
    ""
    mol_width, mol_length = largest_molecule_dimension(molecule_data=molecule_data)
    centroid_array, starting_box_dimensions = generate_centroid_array(n_molecules, mol_width, 
                                                                      padding, grid_type,
                                                                      mol_length,
                                                                      **kwargs)
    
    molecules =  populate_molecule_array(centroid_array, molecule_data, random_ordering)
    return molecules, starting_box_dimensions

def populate_molecule_array(centroid_array, molecule_data, random_ordering):
    """

    Parameters
    ----------
    centroid_array : TYPE
        DESCRIPTION.
    molecule_data : TYPE
        DESCRIPTION.
    random_ordering : TYPE
        DESCRIPTION.

    Returns
    -------
    molecules_list : TYPE
        DESCRIPTION.

    """
    name_index_dict = generate_grid_object_ordering(len(centroid_array), molecule_data, random_ordering)
    molecule_id = 0
    molecules_list = []
    for molecule in molecule_data:
        if molecule["molecule"].name in name_index_dict.keys():
            for centroid_id in name_index_dict[molecule["molecule"].name]:
                new_mol = copy_molecule_to_new_location(molecule["molecule"],
                                                        molecule_id, centroid_array[centroid_id])
                LOGGER.debug("molecule_id: %d new mol id: %d", molecule_id, new_mol.molecule_id)
                molecules_list.append(new_mol)
                molecule_id +=1
    return molecules_list
        

def generate_grid_object_ordering(n_grid_positions, molecule_data, random_ordering):
    """

    Parameters
    ----------
    n_grid_positions : TYPE
        DESCRIPTION.
    molecule_data : TYPE
        DESCRIPTION.
    random_ordering : TYPE
        DESCRIPTION.

    Returns
    -------
    name_index_dict : TYPE
        DESCRIPTION.

    """
    grid_mol = []
    for molecule in molecule_data:
        grid_mol.extend([molecule["molecule"].name]*molecule["frequency"])
    grid_mol.extend(["EMPTY"]*(n_grid_positions -len(grid_mol)))
    if random_ordering:
        random.shuffle(grid_mol)
        
    name_index_dict = {}
    for position, name in enumerate(grid_mol):
        if name not in name_index_dict.keys():
            name_index_dict[name] = [position]
        else:
            name_index_dict[name].append(position)
    return name_index_dict
    

def copy_molecule_to_new_location(molecule, new_id, new_centroid_position):
    """

    Parameters
    ----------
    molecule : TYPE
        DESCRIPTION.
    new_id : TYPE
        DESCRIPTION.
    new_centroid_position : TYPE
        DESCRIPTION.

    Returns
    -------
    mol_copy : TYPE
        DESCRIPTION.

    """
    mol_copy = molecule.create_copy(molecule_id=new_id,
                    potentials=copy.deepcopy(molecule.potentials))
    mol_copy.translate_self(-mol_copy.geometric_centroid +new_centroid_position)
    return mol_copy

def generate_centroid_array(n_molecules, mol_width, padding, grid_type, mol_length, **kwargs):
    """

    Parameters
    ----------
    n_molecules : TYPE
        DESCRIPTION.
    mol_width : TYPE
        DESCRIPTION.
    padding : TYPE
        DESCRIPTION.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    return molarraygen.create_molecule_centroid_array(n_molecules, mol_width, 
                                                      padding, grid_type,
                                                      mol_length=mol_length, **kwargs)

def largest_molecule_dimension(molecule_data):
    """

    Parameters
    ----------
    molecule_data : dict
        DESCRIPTION.

    Returns
    -------
    largest_dimension : float
        Largest dimension of a molecule in Angstroms.
    longest_molecule : float
        Longest molecule length when fully elongated. 

    """
    largest_dimension = 0.0
    longest_molecule = 0.0
    for molecule in molecule_data:
        max_length = np.max(molecule["molecule"].molecule_dimensions)
        mol_length = molecule["molecule"].molecule_length
        if max_length > largest_dimension:
            largest_dimension = max_length
        if mol_length > longest_molecule:
            longest_molecule = mol_length
    return largest_dimension, longest_molecule

def create_molecules_json(molecule_json_array, potentials, **kwargs):
    """

    Parameters
    ----------
    molecule_json : dict
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    **protein_type : string, optional.
        DESCRIPTION.

    Returns
    -------
    molecule_data : TYPE
        DESCRIPTION.
    n_molecules : TYPE
        DESCRIPTION.

    """
    protein_type = kwargs.get("protein_type", "1BPA")
    LOGGER.debug(f"protein_type: {protein_type}")
    molecule_data = []
    n_molecules = 0
    for molecule_json in molecule_json_array:
        if molecule_json["mol_type"] == "protein":
            protein_type = kwargs.get("protein_type", "1BPA")
            kwargs.update({"protein_type": protein_type})
            if protein_type == "1BPA":
                default_potentials = copy.deepcopy(onebpagen.DEFAULT_POTENTIALS_FOR_GROM)
            elif protein_type == "1BPAcatpi":
                default_potentials = copy.deepcopy(onebpagen.DEFAULT_POTENTIALS_FOR_GROM_CATIONPI)
            potentials = kwargs.pop("potentials", default_potentials)
            molecule = onebpagen.generate_protein_from_json_block(molecule_json, potentials,
                                                                  position_generator=coordgen.generate_bead_box,
                                                                **kwargs)
        elif molecule_json["mol_type"] == "nucleic_acid":
            cgna_type = kwargs.get("cgna_type",  "3BPN")
            kwargs.update({"cgna_type": cgna_type})
            if cgna_type == "3BPN":
                default_potentials = copy.deepcopy(nucacidgen.DEFAULT_POTENTIALS_FOR_GROM_3BPN)
            else:
                default_potentials = {}
                potentials = kwargs.pop("potentials", default_potentials)
            molecule = nucacidgen.generate_nucleic_acid_from_json_block(molecule_json, potentials,
                                                                        position_generator=coordgen.generate_nucleic_acid_bead_box,
                                                                        **kwargs)
        else:
            molecule = None
        LOGGER.debug(f"molecule type: {type(molecule)}")
        molecule_data.append({"molecule": molecule,
                              "frequency": molecule_json["frequency"]})
        n_molecules += molecule_json["frequency"]
    
    return molecule_data, n_molecules

def create_molecules(molecule_information, potentials, **kwargs):
    """

    Parameters
    ----------
    molecule_information : dict
        DESCRIPTION.
    potentials : TYPE
        DESCRIPTION.
    **protein_type : string, optional.
        DESCRIPTION.

    Returns
    -------
    molecule_data : TYPE
        DESCRIPTION.
    n_molecules : TYPE
        DESCRIPTION.

    """
    protein_type = kwargs.get("protein_type", "1BPA")
    LOGGER.debug(f"protein_type: {protein_type}")
    molecule_data = []
    n_molecules = 0
    for protein in molecule_information.get("proteins", []):
        filename = protein["filename"]
        molecule = onebpagen.generate_protein_from_residue_list_file(filename, 
                                                                     copy.deepcopy(potentials), 
                                            position_generator=coordgen.generate_bead_box,
                                            protein_type=protein_type)
        LOGGER.debug(f"molecule type: {type(molecule)}")
        molecule_data.append({"molecule": molecule,
                              "frequency": protein["frequency"]})
        n_molecules += protein["frequency"]
    for nucleic_acid in molecule_information.get("nucleic_acids", []):
        filename = nucleic_acid["filename"]
        molecule = nucacidgen.generate_nucleic_acid_from_file(filename, copy.deepcopy(potentials),
                                                              position_generator=coordgen.generate_nucleic_acid_bead_box)
        LOGGER.debug(f"molecule type: {type(molecule)}")
        molecule_data.append({"molecule": molecule,
                              "frequency": nucleic_acid["frequency"]})
        n_molecules += nucleic_acid["frequency"]
    # TODO Add corresponding loop for nucleic acids.
    return molecule_data, n_molecules
