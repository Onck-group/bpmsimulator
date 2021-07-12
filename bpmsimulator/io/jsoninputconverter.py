# -*- coding: utf-8 -*-
"""
JSON input reading.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import json
import bpmsimulator.information.aainformation as bpminf

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


    
def write_system_json(outputfilename, **kwargs):
    ""
    #validatea we have written good JSON that conforms.

    
def create_system_information(**kwargs):
    ""
    system_information_dict = {}
    system_information_dict.update({"sim_type":kwargs.get("sim_type", "singlemol"),
                                    "gmx_call": kwargs.get("gmx_call", ["gmx"]),
                                    "temperature": kwargs.get("temperature", 300.0),
                                    "ion_conc": kwargs.get("ion_conc", 150.0)})
    return system_information_dict



def create_multimolecule_system_json(molecule_json,):
    ""
    

def create_singlemolecule_system_json(molecule_json,**kwargs):
    ""
    
    
def read_molecule_textfile(filename, mol_type="protein"):
    ""
    filecontents = None
    with open(filename, "r") as protein_file:
        file_contents = protein_file.readlines()
        filecontents = [line for line in file_contents]
    mol_name = filecontents[0].strip().replace("%","")
    if mol_type == "protein": 
        sequence =  [bpminf.RES_LIB[aa] for aa in filecontents[1].strip()]
    elif mol_type == "nucleic_acid":
        sequence = [base_code for base_code in file_contents[1].strip()]
    return { "mol_name":mol_name,
            "sequence":sequence,
            "mol_type": mol_type,
            }