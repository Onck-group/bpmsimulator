# -*- coding: utf-8 -*-
"""
JSON input reading.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import json
import bpmsimulator.information.aainformation as bpminf

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_singlemol_json(
    outputfilename,
    sequence,
    is_filename=False,
    mol_type="protein",
    mol_name=None,
    **kwargs
):
    """"""
    molecule_json = create_molecule_json(
        sequence,
        is_filename=is_filename,
        mol_type=mol_type,
        mol_name=mol_name,
        **kwargs
    )
    system_json = create_singlemolecule_system_json(molecule_json, **kwargs)
    write_system_json(outputfilename, system_json)


def create_multimolecule_json(outputfilename, molecule_data_list, **kwargs):
    """"""
    molecules_json = assemble_molecule_json(molecule_data_list, **kwargs)
    system_json = create_multimolecule_system_json(molecules_json, **kwargs)
    write_system_json(outputfilename, system_json)


def write_system_json(outputfilename, system_json):
    """"""
    # validatea we have written good JSON that conforms.
    with open(outputfilename, "w") as outfile:
        json.dump(system_json, outfile, indent=2, sort_keys=True)


def create_system_information(**kwargs):
    """"""
    system_information_dict = {}
    system_information_dict.update(
        {
            "sim_type": kwargs.get("sim_type", "singlemol"),
            "temperature": kwargs.get("temperature", 300.0),
            "ion_conc": kwargs.get("ion_conc", 150.0),
        }
    )
    system_information_dict.update({"cg_models": assign_cg_models(**kwargs)})
    if kwargs.get("sim_type", "singlemol") == "multimol":
        system_information_dict.update(
            {
                "target_conc": kwargs.get("target_conc", 200.0),
                "conc_type": kwargs.get("conc_type", "molecule"),
                "target_species": kwargs.get("target_species", "ALL_MOLECULES"),
                "scale_factor": kwargs.get("scale_factor", 10),
            }
        )
    return system_information_dict


def assign_cg_models(**kwargs):
    """"""
    protein_model = kwargs.get("protein_type", "1BPAcatpi")
    cg_models = {"protein": protein_model, "nucleic_acid": "3BPN"}
    return cg_models


def create_multimolecule_system_json(molecule_json, **kwargs):
    """"""
    system_json = create_system_information(sim_type="multimol", **kwargs)
    system_json["molecules"] = molecule_json
    return system_json


def assemble_molecule_json(molecule_data_list, **kwargs):
    """"""
    molecules_json = []
    for molecule_data in molecule_data_list:
        pdb_file = molecule_data.get("pdb_file", False)
        sequence = molecule_data.pop("sequence")
        molecules_json.append(
            create_molecule_json(
                sequence,
                is_filename=kwargs.get("is_filename", pdb_file),
                # mol_type=molecule_data.get("mol_type", "protein"),
                # mol_name=molecule_data.get("mol_name", None),
                # frequency=molecule_data.get("frequency", None),
                # pdb_file=pdb_file,
                # pdb_type=molecule_data.get("pdb_type", "atomic"),
                **molecule_data
            )
        )
        molecule_data["sequence"] = sequence
    return molecules_json


def create_singlemolecule_system_json(molecule_json, **kwargs):
    """"""
    system_json = create_system_information(sim_type="singlemol", **kwargs)
    system_json["molecule"] = molecule_json
    return system_json


def create_molecule_json(
    sequence,
    is_filename=False,
    mol_type="protein",
    mol_name=None,
    frequency=None,
    pdb_file=False,
    **kwargs
):
    """"""
    if not is_filename:
        # we assume we have a FASTA sequence.
        molecule_json = create_molecule_from_fasta_sequence(
            mol_name, sequence, mol_type=mol_type
        )
        if "label_data" in kwargs.keys():
            molecule_json["label_data"] = kwargs.get("label_data")
        # Propagate bead_prefix for molecule-specific bead types
        if kwargs.get("bead_prefix"):
            molecule_json["bead_prefix"] = kwargs["bead_prefix"]
        if kwargs.get("prefix_residues"):
            molecule_json["prefix_residues"] = kwargs["prefix_residues"]
    elif is_filename and pdb_file:
        # This is for coordinate data.
        molecule_json = create_molecule_from_pdb_file(
            mol_name,
            sequence,
            mol_type=mol_type,
            pdb_type=kwargs.get("pdb_type", "atomic"),
            domain_data=kwargs.get("domain_data"),
            domain_connections = kwargs.get("domain_connections"),
            inter_domain_constraints= kwargs.get("inter_domain_constraints"),
            bead_prefix=kwargs.get("bead_prefix", ""),
            prefix_residues=kwargs.get("prefix_residues", []),
        )
    else:
        molecule_json = read_molecule_textfile(sequence, mol_type=mol_type)
    if frequency is not None:
        molecule_json["frequency"] = frequency
    return molecule_json


def create_molecule_from_pdb_file(
    mol_name, pdb_file, mol_type="protein", pdb_type="atomic", domain_data=None,
    domain_connections=None, inter_domain_constraints=None,
    bead_prefix="", prefix_residues=None,
):
    """"""
    pdb_contents = None
    with open(pdb_file, "r") as pdbfile:
        pdb_contents = pdbfile.read()
    
    mol_json = {
        "mol_name": mol_name,
        "pdb_contents": pdb_contents,
        "pdb_type": pdb_type,
        "mol_type": mol_type,
    }
    if domain_connections is not None:
        mol_json["domain_connections"] = convert_domain_connections(domain_connections)
    if domain_data is not None:
        mol_json["domain_data"] = domain_data
    if inter_domain_constraints is not None:
        mol_json["inter_domain_constraints"] = inter_domain_constraints
    if bead_prefix:
        mol_json["bead_prefix"] = bead_prefix
    if prefix_residues:
        mol_json["prefix_residues"] = prefix_residues
    return mol_json

def convert_domain_connections(domain_connections):
    ""
    if isinstance(list(domain_connections.keys())[0], tuple):
        return {
            f"{domain_names[0]}_-_{domain_names[1]}": domain_indices for domain_names, domain_indices in domain_connections.items()
        }
    else:
        return domain_connections


def create_molecule_from_fasta_sequence(mol_name, sequence, mol_type="protein"):
    """"""

    if mol_type == "protein":
        sequence = [bpminf.RES_LIB[aa] for aa in sequence.strip()]
    elif mol_type == "nucleic_acid":
        sequence = [base_code for base_code in sequence.strip()]
    elif mol_type == "ligand":
        sequence = None
    elif mol_type == "crowder":
        sequence = [monomer for monomer in sequence]
    return {
        "mol_name": mol_name,
        "sequence": sequence,
        "mol_type": mol_type,
    }


def read_molecule_textfile(filename, mol_type="protein"):
    """"""
    filecontents = None
    with open(filename, "r") as protein_file:
        file_contents = protein_file.readlines()
        filecontents = [line for line in file_contents]
    mol_name = filecontents[0].strip().replace("%", "")
    if mol_type == "protein":
        sequence = [bpminf.RES_LIB[aa] for aa in filecontents[1].strip()]
    elif mol_type == "nucleic_acid":
        sequence = [base_code for base_code in file_contents[1].strip()]
    return {
        "mol_name": mol_name,
        "sequence": sequence,
        "mol_type": mol_type,
    }
