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

def create_singlemol_json(outputfilename, sequence, is_filename=False,
                          mol_type="protein", mol_name=None, **kwargs):
    ""
    if not is_filename:
        #we assume we have a FASTA sequence.
        molecule_json = create_molecule_from_fasta_sequence(mol_name, sequence,
                                                            mol_type=mol_type)
    else:
        molecule_json = read_molecule_textfile(sequence, mol_type=mol_type)
    system_json = create_singlemolecule_system_json(molecule_json, **kwargs)
    write_system_json(outputfilename, system_json)
    
def write_system_json(outputfilename, system_json):
    ""
    #validatea we have written good JSON that conforms.
    with open(outputfilename, "w") as outfile:
        json.dump(system_json, outputfilename, indent=2, sort_keys=True)
    
def create_system_information(**kwargs):
    ""
    system_information_dict = {}
    system_information_dict.update({"sim_type":kwargs.get("sim_type", "singlemol"),
                                    "gmx_call": kwargs.get("gmx_call", ["gmx"]),
                                    "temperature": kwargs.get("temperature", 300.0),
                                    "ion_conc": kwargs.get("ion_conc", 150.0)})
    if kwargs.get("sim_type", "singlemol") == "multimol":
        system_information_dict.update({kwargs.get("target_conc",200.0),
                                        kwargs.get("conc_type","molecule"),
                                        kwargs.get("target_species", "ALL_MOLECULES"),})
    return system_information_dict

def create_multimolecule_system_json(molecule_json, **kwargs):
    ""
    system_json = create_system_information(**kwargs)
    system_json["molecules"] = molecule_json
    return system_json

def create_singlemolecule_system_json(molecule_json,**kwargs):
    ""
    system_json = create_system_information(sim_type="singlemol", **kwargs)
    system_json["molecule"] = molecule_json
    return system_json



def create_molecule_from_fasta_sequence(mol_name, sequence, mol_type="protein"):
    ""
    
    if mol_type == "protein": 
        sequence =  [bpminf.RES_LIB[aa] for aa in sequence.strip()]
    elif mol_type == "nucleic_acid":
        sequence = [base_code for base_code in sequence.strip()]
    return { "mol_name":mol_name,
            "sequence":sequence,
            "mol_type": mol_type,
            }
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