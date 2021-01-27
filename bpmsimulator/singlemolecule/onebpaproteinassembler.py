# -*- coding: utf-8 -*-
"""
1BPA protein system assembler for running calculations on a single protein.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
from  bpmsimulator.classes.system.singlemoleculesystem import SingleMoleculeSystem
import bpmsimulator.io.biomoleculewriter as biowriter
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.information.gromacsdefaults as gromacsdefaults
import bpmsimulator.io.topcreator as topcreator
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

DEFAULT_POTENTIALS_FOR_GROM = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB": OnebpaCoulombPotential(150.0, 300.0),
                             "DISPERSION":OnebpaDispersionPotential()}

def assemble_openmm_protein(filename, potentials, **kwargs):
    ""
    protein = onebpagen.generate_protein_from_residue_list_file(filename, potentials)
    filenames = create_protein_inf_filenames(protein, **kwargs)
    biowriter.write_pdb_file(protein, filenames["pdb"])
    protein_system = SingleMoleculeSystem(protein,pbc_type=kwargs.get("pbc_type","length"))
    return filenames["pdb"], protein_system
                                                                

def assemble_gromacs_onebpa_protein(filename, potentials, **kwargs):
    ""
    protein = onebpagen.generate_protein_from_residue_list_file(filename, potentials,)
    gromacs_files = get_gromacs_files(nonbonded_filename=kwargs.pop("nonbonded_filename","nonbondedtable.xvg"), **kwargs)
    protein_information_files = create_protein_information_files(protein, **kwargs)
    bead_forcefield_filename = create_bead_forcefield_itp(kwargs.get("bead_itp", "forcefield.itp"))
    top_file = create_top_file(protein, kwargs.pop("top_filename", "chain.top"),
                               protein_itp=protein_information_files["itp"])
    return {"protein":protein, 
            **gromacs_files,
            "protein_inf_files": protein_information_files, 
            "bead_itp": bead_forcefield_filename,
            "top_file": top_file}
    

def create_protein_information_files(protein, **kwargs):
    ""
    filenames = create_protein_inf_filenames(protein, **kwargs)
    biowriter.write_pdb_file(protein, filenames["pdb"])
    biowriter.write_itp_file(protein, filenames["itp"])
    biowriter.write_ndx_file(protein, filenames["ndx"])
    return filenames
    
def create_protein_inf_filenames(protein, **kwargs):
    ""
    pdb_filename = protein.name + ".pdb"
    itp_filename = protein.name + ".itp"
    ndx_filename = protein.name + ".ndx"
    return {"pdb":pdb_filename,
            "itp":itp_filename,
            "ndx":ndx_filename}

def create_bead_forcefield_itp(filename):
    ""
    with open(filename, "w") as bead_file:
        bead_file.write(onebpadata.create_nb_forcefieldtable())
    return filename

def create_top_file(protein, filename, **kwargs):
    ""
    top_arguments = {"defaults": gromacsdefaults.TOP_DEFAULTS,
                        "itpfiles": [kwargs.get("bead_itp","forcefield.itp"),
                                     kwargs.get("protein_itp")],
                        "name": protein.name,
                        "molecules": {protein.name:1}}
    top_contents = topcreator.create_top_contents(**top_arguments)
    with open(filename, "w") as top_file:
        top_file.write(top_contents)
    return filename
    
def get_gromacs_files(nonbonded_filename, **kwargs):
    ""
    bonded_potentials = onebpadata.get_bonded_table_filenames()
    nonbonded_potential  = onebpadata.get_nonbonded_potential_filename(nonbonded_filename,
                                                                       ion_conc=kwargs.get("ion_conc", 150),
                                                                       temperature=kwargs.get("temperature", 300),
                                                                       sigma=kwargs.get("sigma", 0.6))
    mdp_files = kwargs.get("mdpfiles", onebpadata.get_mdp_filenames())
    return {"bonded_potential_files":bonded_potentials,
            "nonbonded_potential_file": nonbonded_potential,
            "mdp_files":mdp_files}