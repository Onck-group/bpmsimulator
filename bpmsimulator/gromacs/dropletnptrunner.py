# -*- coding: utf-8 -*-
"""
Script for generating input commands for running a droplet simulation without NPT step.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import copy
import bpmsimulator.gromacs.argassembler as argassembler
import bpmsimulator.multimolecule.llpssystemassembler as llpssystemassembler

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)



def create_full_gromacs_commands_from_inputtype(molecule_information,
                                                potentials=None, **kwargs):
    ""
    llps_data = llpssystemassembler.create_multimolecule_gromacs_data(molecule_information, potentials, **kwargs)
    
    return create_full_gromacs_commands(llps_data, **kwargs)

def create_full_gromacs_commands(llps_data, **kwargs):
    ""

    return {
        "small_editconf": create_smallbox_editconf(llps_data, **kwargs),
        "small_EM_grompp": create_grompp_small_box_minimisation(llps_data, **kwargs),
        "small_EM_mdrun": create_mdrun_small_box_minimisation(llps_data, **kwargs),
        "small_EQ_grompp": create_grompp_small_box_equilibration(llps_data, **kwargs),
        "small_EQ_mdrun": create_mdrun_small_box_equilibration(llps_data, **kwargs),
        "small_EQ_NPT_grompp": create_grompp_small_box_npt_equilibration(llps_data, **kwargs),
        "small_EQ_NPT_mdrun": create_mdrun_small_box_npt_equilibration(llps_data, **kwargs),
        "trjconv": create_trjconv_box_growth(llps_data, **kwargs),
        "large_editconf": create_editconf_box_growth(llps_data, **kwargs),
        "large_EM_grompp": create_grompp_large_box_minimisation(llps_data, **kwargs),
        "large_EM_mdrun": create_mdrun_large_box_minimisation(llps_data, **kwargs),
        "large_EQ_grompp": create_grompp_large_box_equilibration(llps_data, **kwargs),
        "large_EQ_mdrun": create_mdrun_large_box_equilibration(llps_data, **kwargs)
            }

def create_smallbox_editconf(llps_data, **kwargs):
    ""
    default_box_size = llps_data["system"].periodic_boundaryconditions.get_initial_pbcs().gromacs_box_vector()
    box_size = kwargs.get("boxsize", default_box_size)
    center = kwargs.get("center", default_box_size/2)
    input_pdb = llps_data["system_inf_files"]["pdb"]
    output_pdb = create_new_filename(input_pdb, ".pdb", "smallbox.pdb")
    return argassembler.generate_edit_conf_args(input_pdb=input_pdb, output_pdb=output_pdb, boxsize=box_size, center=center)

def create_grompp_small_box_minimisation(llps_data, **kwargs):
    ""
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "smallbox.pdb")
    mdp = llps_data["mdp_files"]["small_EM"]
    top = llps_data["system_inf_files"]["top"]
    ndx = llps_data["system_inf_files"]["ndx"]
    tpr_out = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.tpr")
    mdout = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.mdp")
    return argassembler.generate_grompp_args(pdb=pdb, mdp=mdp,
                                             top=top, ndx=ndx,
                                             tpr_out=tpr_out,
                                             mdout=mdout)
    
def create_mdrun_small_box_minimisation(llps_data, **kwargs):
    ""
    gmx_call = kwargs.pop("gmx_call", "gmx")
    tpr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.tpr")
    trr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.trr")
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.pdb")
    log = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.log")
    edr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.edr")
    cpt_file = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.cpt")
    nonbonded_potential_file = llps_data["nonbonded_potential_file"]
    bonded_potential_files = llps_data["bonded_potential_files"]
    
    return argassembler.generate_mdrun_args(gmx_call, tpr=tpr, trr=trr,
                                            pdb=pdb, log=log, edr=edr,
                                            cpt_file=cpt_file,
                                            nonbonded_potential_file=nonbonded_potential_file,
                                            bonded_potential_files=bonded_potential_files,
                                            pairstable=llps_data.get("pairstable",None),
                                            )    
    
def create_grompp_small_box_equilibration(llps_data, **kwargs):
    ""
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEM.pdb")
    mdp = llps_data["mdp_files"]["small_EQ"]
    top = llps_data["system_inf_files"]["top"]
    ndx = llps_data["system_inf_files"]["ndx"]
    tpr_out = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.tpr")
    mdout = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.mdp")
    return argassembler.generate_grompp_args(pdb=pdb, mdp=mdp,
                                             top=top, ndx=ndx,
                                             tpr_out=tpr_out,
                                             mdout=mdout)

    
def create_mdrun_small_box_equilibration(llps_data, **kwargs):
    ""
    gmx_call = kwargs.pop("gmx_call", "gmx")
    tpr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.tpr")
    trr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.trr")
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.pdb")
    log = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.log")
    edr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.edr")
    cpt_file = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.cpt")
    nonbonded_potential_file = llps_data["nonbonded_potential_file"]
    bonded_potential_files = llps_data["bonded_potential_files"]
    
    return argassembler.generate_mdrun_args(gmx_call, tpr=tpr, trr=trr,
                                            pdb=pdb, log=log, edr=edr,
                                            cpt_file=cpt_file,
                                            nonbonded_potential_file=nonbonded_potential_file,
                                            bonded_potential_files=bonded_potential_files,
                                            pairstable=llps_data.get("pairstable",None),
                                            )
    
def create_grompp_small_box_npt_equilibration(llps_data, **kwargs):
    ""
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ.pdb")
    mdp = llps_data["mdp_files"]["small_EQ_NPT"]
    top = llps_data["system_inf_files"]["top"]
    ndx = llps_data["system_inf_files"]["ndx"]
    tpr_out = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.tpr")
    mdout = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.mdp")
    return argassembler.generate_grompp_args(pdb=pdb, mdp=mdp,
                                             top=top, ndx=ndx,
                                             tpr_out=tpr_out,
                                             mdout=mdout)

    
def create_mdrun_small_box_npt_equilibration(llps_data, **kwargs):
    ""
    gmx_call = kwargs.pop("gmx_call", "gmx")
    tpr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.tpr")
    trr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.trr")
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.pdb")
    log = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.log")
    edr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.edr")
    cpt_file = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.cpt")
    nonbonded_potential_file = llps_data["nonbonded_potential_file"]
    bonded_potential_files = llps_data["bonded_potential_files"]
    
    return argassembler.generate_mdrun_args(gmx_call, tpr=tpr, trr=trr,
                                            pdb=pdb, log=log, edr=edr,
                                            cpt_file=cpt_file,
                                            nonbonded_potential_file=nonbonded_potential_file,
                                            bonded_potential_files=bonded_potential_files,
                                            pairstable=llps_data.get("pairstable",None),
                                            )

def create_trjconv_box_growth(llps_data, **kwargs):
    ""
    input_pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.pdb")
    output_pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallWhole.pdb")
    tpr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallEQ_NPT.tpr")
    return argassembler.generate_trjconv_args(input_pdb=input_pdb,
                                              output_pdb=output_pdb,
                                              tpr=tpr)

def create_editconf_box_growth(llps_data, **kwargs):
    ""
    n_species = llps_data["system"].number_of_molecules if kwargs.get("conc_type", "molecule") else llps_data["system"].number_of_beads
    secondary_pbc = llps_data["system"].get_secondary_pbc(n_species=n_species,
                                                          **kwargs)
    default_box_size = secondary_pbc.gromacs_box_vector() #*kwargs.get("box_scalingfactor",3.0)
    box_size = kwargs.get("boxsize", default_box_size)
    center = kwargs.get("center", default_box_size/2)
    input_pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_smallWhole.pdb")
    output_pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_large.pdb")
    return argassembler.generate_edit_conf_args(input_pdb=input_pdb, output_pdb=output_pdb, boxsize=box_size, center=center)



def create_grompp_large_box_minimisation(llps_data, **kwargs):
    ""
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_large.pdb")
    mdp = llps_data["mdp_files"]["large_EM"]
    top = llps_data["system_inf_files"]["top"]
    ndx = llps_data["system_inf_files"]["ndx"]
    tpr_out = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.tpr")
    mdout = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.mdp")
    return argassembler.generate_grompp_args(pdb=pdb, mdp=mdp,
                                             top=top, ndx=ndx,
                                             tpr_out=tpr_out,
                                             mdout=mdout)
    
def create_mdrun_large_box_minimisation(llps_data, **kwargs):
    ""
    gmx_call = kwargs.pop("gmx_call", "gmx")
    tpr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.tpr")
    trr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.trr")
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.pdb")
    log = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.log")
    edr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.edr")
    cpt_file = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.cpt")
    nonbonded_potential_file = llps_data["nonbonded_potential_file"]
    bonded_potential_files = llps_data["bonded_potential_files"]
    
    return argassembler.generate_mdrun_args(gmx_call, tpr=tpr, trr=trr,
                                            pdb=pdb, log=log, edr=edr,
                                            cpt_file=cpt_file,
                                            nonbonded_potential_file=nonbonded_potential_file,
                                            bonded_potential_files=bonded_potential_files,
                                            pairstable=llps_data.get("pairstable",None),
                                            )
    
def create_grompp_large_box_equilibration(llps_data, **kwargs):
    ""
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEM.pdb")
    mdp = llps_data["mdp_files"]["large_EQ"]
    top = llps_data["system_inf_files"]["top"]
    ndx = llps_data["system_inf_files"]["ndx"]
    tpr_out = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEQ.tpr")
    mdout = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEQ.mdp")
    return argassembler.generate_grompp_args(pdb=pdb, mdp=mdp,
                                             top=top, ndx=ndx,
                                             tpr_out=tpr_out,
                                             mdout=mdout)

def create_mdrun_large_box_equilibration(llps_data, **kwargs):
    ""
    gmx_call = kwargs.pop("gmx_call", "gmx")
    tpr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEQ.tpr")
    trr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEQ.trr")
    pdb = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEQ.pdb")
    log = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEQ.log")
    edr = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEQ.edr")
    cpt_file = create_new_filename(llps_data["system_inf_files"]["pdb"], ".pdb", "_largeEQ.cpt")
    nonbonded_potential_file = llps_data["nonbonded_potential_file"]
    bonded_potential_files = llps_data["bonded_potential_files"]
    return argassembler.generate_mdrun_args(gmx_call, tpr=tpr, trr=trr,
                                            pdb=pdb, log=log, edr=edr,
                                            cpt_file=cpt_file,
                                            nonbonded_potential_file=nonbonded_potential_file,
                                            bonded_potential_files=bonded_potential_files,
                                            pairstable=llps_data.get("pairstable",None),
                                            )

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