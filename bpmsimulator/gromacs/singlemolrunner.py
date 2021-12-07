# -*- coding: utf-8 -*-
"""
Script for generating input commands for running a single molecule.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import math
import copy
import bpmsimulator.gromacs.argassembler as argassembler
import bpmsimulator.io.jsoninputreader as jsoninputreader
import bpmsimulator.singlemolecule.onebpaproteinassembler as onebpaproteinassembler
import bpmsimulator.singlemolecule.nucleicacidassembler as nucleicacidassembler
from  bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


def create_full_commands_from_input_structure(filename, input_type, **kwargs):
    ""
    
    if input_type == "AAstring":
        protein_type = kwargs.get("protein_type", "1BPA")
        if protein_type == "1BPA":
            default_potentials = copy.deepcopy(onebpaproteinassembler.DEFAULT_POTENTIALS_FOR_GROM)
        elif protein_type == "1BPAcatpi":
            default_potentials = copy.deepcopy(onebpaproteinassembler.DEFAULT_POTENTIALS_FOR_GROM_CATIONPI)
        potentials = kwargs.pop("potentials", default_potentials)    
        single_mol_data = onebpaproteinassembler.assemble_gromacs_onebpa_protein(filename,
                                                                                 potentials,
                                                                                 **kwargs)
    elif input_type=="NAstring":
        cgna_type = kwargs.get("cgna_type", "3BPN")
        if cgna_type == "3SPN":
            default_potentials = copy.deepcopy(nucleicacidassembler.DEFAULT_POTENTIALS_FOR_GROM_3SPN)
        elif cgna_type == "3BPN":
            default_potentials = copy.deepcopy(nucleicacidassembler.DEFAULT_POTENTIALS_FOR_GROM_3BPN)
        else:
            default_potentials = {}
        potentials = kwargs.pop("potentials", default_potentials)
        single_mol_data = nucleicacidassembler.assemble_gromacs_nucleic_acid(filename,
                                                                                     potentials,
                                                                                     **kwargs)
    elif input_type=="JSON":
        single_mol_data = create_system_from_json_file(filename, **kwargs)
    else:
        single_mol_data = None
        
    return create_full_gromacs_commands(single_mol_data, **kwargs)
    

def create_system_from_json_file(json_filename, **kwargs):
    ""
    #TODO: switch to validate once schema is written
    system_input_data = jsoninputreader.read_json_file(json_filename)
    LOGGER.debug(f"kwargs input: {kwargs}")
    LOGGER.debug(f"system data: {system_input_data}")
    if system_input_data.get("sim_type", "singlemol") != "singlemol":
        raise ValueError("This JSON does not describe a single molecule system")

    molecule_json = system_input_data["molecule"]
    if molecule_json["mol_type"] == "protein":
        LOGGER.info(f"models: {system_input_data['cg_models']}")
        protein_type = kwargs.get("protein_type", system_input_data["cg_models"].get("protein", "1BPA"))
        kwargs.update({"protein_type": protein_type})
        
        if protein_type == "1BPA":
            default_potentials = copy.deepcopy(onebpaproteinassembler.DEFAULT_POTENTIALS_FOR_GROM)
        elif protein_type == "1BPAcatpi":
            default_potentials = copy.deepcopy(onebpaproteinassembler.DEFAULT_POTENTIALS_FOR_GROM_CATIONPI)
        potentials = kwargs.pop("potentials", default_potentials)
        LOGGER.info(f"protein type: {protein_type}, kwargs: {kwargs}")
        molecule = onebpaproteinassembler.generate_protein_from_json_block(molecule_json, potentials,
                                                                **kwargs)
    elif molecule_json["mol_type"] == "nucleic_acid":
        cgna_type = kwargs.get("cgna_type", kwargs.get(system_input_data["cg_models"].get("nucleic_acid") , "3BPN"))
        kwargs.update({"cgna_type": cgna_type})
        if cgna_type == "3BPN":
            default_potentials = copy.deepcopy(nucleicacidassembler.DEFAULT_POTENTIALS_FOR_GROM_3BPN)
        else:
            default_potentials = {}
        potentials = kwargs.pop("potentials", default_potentials)
        molecule = nucleicacidassembler.generate_nucleic_acid_from_json_block(molecule_json, potentials,
                                                                              **kwargs)
    else:
        molecule = None

    system = SingleMoleculeSystem(molecule, mdp_files=kwargs.get("mdpfiles"))

    gromacs_files = system.get_gromacs_simulation_data(kwargs.pop("nonbonded_filename", "nonbondedtable.xvg"), **kwargs)
    protein_information_files = system.get_filename_data(**kwargs)
    return {**gromacs_files,
            'system': system,
            'system_inf_files':protein_information_files,
            }

def create_full_gromacs_commands(single_mol_data, **kwargs):
    ""

    return {
            "editconf": create_edit_conf_commands(single_mol_data, **kwargs),
            "em_grompp": create_em_grompp_commands(single_mol_data, **kwargs),
            "em_mdrun": create_em_mdrun_commands(single_mol_data, **kwargs),
            "eq_grompp": create_eq_grompp_commands(single_mol_data, **kwargs),
            "eq_mdrun": create_eq_mdrun_commands(single_mol_data, **kwargs),
            "md_grompp": create_md_grompp_commands(single_mol_data, **kwargs),
            "md_mdrun": create_md_mdrun_commands(single_mol_data, **kwargs),
            }

def create_edit_conf_commands(single_mol_data, **kwargs):
    ""
    default_box_size = math.ceil(len(single_mol_data["system"].molecule.monomers)/12.0)+12
    box_size = kwargs.get("boxsize", default_box_size)
    center = kwargs.get("center", default_box_size/2)
    input_pdb = single_mol_data["system_inf_files"]["pdb"]
    output_pdb = create_new_filename(input_pdb, ".pdb", "box.pdb")
    return argassembler.generate_edit_conf_args(input_pdb=input_pdb, output_pdb=output_pdb, boxsize=box_size, center=center)

def create_em_grompp_commands(single_mol_data, **kwargs):
    ""
    pdb = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "box.pdb")
    mdp = single_mol_data["mdp_files"]["EM"]
    top = single_mol_data["system_inf_files"]["top"]
    ndx = single_mol_data["system_inf_files"]["ndx"]
    tpr_out = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.tpr")
    mdout = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.mdp")
    return argassembler.generate_grompp_args(pdb=pdb, mdp=mdp,
                                             top=top, ndx=ndx,
                                             tpr_out=tpr_out,
                                             mdout=mdout)


def create_em_mdrun_commands(single_mol_data, **kwargs):
    ""
    gmx_call = kwargs.pop("gmx_call", "gmx")
    threadset = False if "nthreads" in kwargs.keys() and gmx_call !="gmx" else False
    tpr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.tpr")
    trr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.trr")
    pdb = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.pdb")
    log = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.log")
    edr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.edr")
    cpt_file = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.cpt")
    nonbonded_potential_file = single_mol_data["nonbonded_potential_file"]
    bonded_potential_files = single_mol_data["bonded_potential_files"]
    maxh = kwargs.get("maxh", 0.5)
    return argassembler.generate_mdrun_args(gmx_call, tpr=tpr, trr=trr,
                                            pdb=pdb, log=log, edr=edr,
                                            cpt_file=cpt_file,
                                            nonbonded_potential_file=nonbonded_potential_file,
                                            bonded_potential_files=bonded_potential_files,
                                            pairstable=single_mol_data.get("pairtable", None),
                                            maxh=maxh,
                                            threadset=threadset,
                                            **kwargs)


def create_eq_grompp_commands(single_mol_data, **kwargs):
    ""
    pdb = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EM.pdb")
    mdp = single_mol_data["mdp_files"]["EQ"]
    top = single_mol_data["system_inf_files"]["top"]
    ndx = single_mol_data["system_inf_files"]["ndx"]
    tpr_out = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.tpr")
    mdout = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.mdp")
    return argassembler.generate_grompp_args(pdb=pdb, mdp=mdp,
                                             top=top, ndx=ndx,
                                             tpr_out=tpr_out,
                                             mdout=mdout)
    
def create_eq_mdrun_commands(single_mol_data, **kwargs):
    ""
    gmx_call = kwargs.pop("gmx_call", "gmx")
    threadset = False if "nthreads" in kwargs.keys() and gmx_call !="gmx" else False
    tpr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.tpr")
    trr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.trr")
    pdb = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.pdb")
    log = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.log")
    edr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.edr")
    cpt_file = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.cpt")
    nonbonded_potential_file = single_mol_data["nonbonded_potential_file"]
    bonded_potential_files = single_mol_data["bonded_potential_files"]
    maxh = kwargs.get("maxh", 0.5)
    return argassembler.generate_mdrun_args(gmx_call, tpr=tpr, trr=trr,
                                            pdb=pdb, log=log, edr=edr,
                                            cpt_file=cpt_file,
                                            nonbonded_potential_file=nonbonded_potential_file,
                                            bonded_potential_files=bonded_potential_files,
                                            pairstable=single_mol_data.get("pairtable", None),
                                            maxh=maxh,
                                            threadset=threadset,
                                            **kwargs)

def create_md_grompp_commands(single_mol_data, **kwargs):
    ""
    pdb = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_EQ.pdb")
    mdp = single_mol_data["mdp_files"]["MD"]
    top = single_mol_data["system_inf_files"]["top"]
    ndx = single_mol_data["system_inf_files"]["ndx"]
    tpr_out = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_MD.tpr")
    mdout = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_MD.mdp")
    return argassembler.generate_grompp_args(pdb=pdb, mdp=mdp,
                                             top=top, ndx=ndx,
                                             tpr_out=tpr_out,
                                             mdout=mdout)
    
def create_md_mdrun_commands(single_mol_data, **kwargs):
    ""
    gmx_call = kwargs.pop("gmx_call", "gmx")
    threadset = False if "nthreads" in kwargs.keys() and gmx_call !="gmx" else False
    tpr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_MD.tpr")
    trr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_MD.trr")
    pdb = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_MD.pdb")
    log = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_MD.log")
    edr = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_MD.edr")
    cpt_file = create_new_filename(single_mol_data["system_inf_files"]["pdb"], ".pdb", "_MD.cpt")
    nonbonded_potential_file = single_mol_data["nonbonded_potential_file"]
    bonded_potential_files = single_mol_data["bonded_potential_files"]
    return argassembler.generate_mdrun_args(gmx_call, tpr=tpr, trr=trr,
                                            pdb=pdb, log=log, edr=edr,
                                            cpt_file=cpt_file,
                                            nonbonded_potential_file=nonbonded_potential_file,
                                            bonded_potential_files=bonded_potential_files,
                                            pairstable=single_mol_data.get("pairtable", None),
                                            threadset=threadset,
                                            **kwargs)
    
    
def create_new_filename(filename, old_suffix, new_suffix):
    """Create new filename based on given filename, replacing suffix.

    Parameters
    ----------
    filename : TYPE
        DESCRIPTION.
    old_suffix : TYPE
        DESCRIPTION.
    new_suffix : TYPE
        DESCRIPTION.

    Returns
    -------
    TYPE
        DESCRIPTION.

    """
    return filename.replace(old_suffix, new_suffix)