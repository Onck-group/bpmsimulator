# -*- coding: utf-8 -*-
"""
1BPA simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import copy
import bpmsimulator.tablegenerators.onebpanonbondedpotential as onebpatabgen

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"



bl        = 0.38	#nm 			Bond length between two beads (0.38 is carbon-carbon bond length).
K_b	      = 8038  	#kJ/nm^2/mol 	Spring constant of said bond.


DEFAULT_eps_HP    = 13			#kJ/mol
eps_rep   = 10			#kJ/mol
DEFAULT_ALPHA     = 0.27		#Free parameter

mass      = 124			#Da 			Average residue mass.
sigma     = 0.60		#nm 			Average bead diameter.

e_0 = 8.85418781*10**-12 #Permittivity in SI units.
z = 0.25 #nm
S_s = 80 

DEFAULT_charge    = {'A':0,    'R':1,     'N':0,    'D':-1,    'C':0,
             'Q':0,    'E':-1,    'G':0,    'H':0,    'I':0,
             'L':0,    'K':1,     'M':0,    'F':0,    'P':0,
             'S':0,    'T':0,    'W':0,    'Y':0,    'V':0}
DEFAULT_HP_dict   = {'A':0.70, 'R':0.005, 'N':0.33, 'D':0.005, 'C':0.68,
             'Q':0.64, 'E':0.005, 'G':0.41, 'H':0.53, 'I':0.98,
             'L':1.00, 'K':0.005, 'M':0.78, 'F':1.00, 'P':0.65,
             'S':0.45, 'T':0.51, 'W':0.96, 'Y':0.82, 'V':0.94}
DEFAULT_REPULSION = {'A':eps_rep, 'R':eps_rep, 'N':eps_rep, 'D':eps_rep, 'C':eps_rep,
             'Q':eps_rep, 'E':eps_rep, 'G':eps_rep, 'H':eps_rep, 'I':eps_rep,
             'L':eps_rep, 'K':eps_rep, 'M':eps_rep, 'F':eps_rep, 'P':eps_rep,
             'S':eps_rep, 'T':eps_rep, 'W':eps_rep, 'Y':eps_rep, 'V':eps_rep}

DEFAULT_CATION_PI_EPSILON_DICT = { #kJ/mol
    "RF":4.3,
    "RY":5.0,
    "RW":6.7,
    "KF":1.79,
    "KY":3.13,
    "KW":4.26,
        }

DEFAULT_ELECTROSTATIC_EPSILON_DICT = { #kJ/mol
    "RR":{"C6":eps_rep, "C12": eps_rep},
    "RK":{"C6":eps_rep, "C12": eps_rep},
    "RD":{"C6":eps_rep, "C12": eps_rep},
    "RE":{"C6":eps_rep, "C12": eps_rep},
    "KK":{"C6":eps_rep, "C12": eps_rep},
    "KD":{"C6":eps_rep, "C12": eps_rep},
    "KE":{"C6":eps_rep, "C12": eps_rep},
    "DD":{"C6":eps_rep, "C12": eps_rep},
    "DE":{"C6":eps_rep, "C12": eps_rep},
    "EE":{"C6":eps_rep, "C12": eps_rep},
    
    }

r_catpi = 0.45 #nm Distance for cation-pi interactions in 1BPA-catpi.

def get_mdp_filenames():
    ""
    em_file = (RESOURCES_PATH / "1bpa/EM_chain.mdp").absolute().as_posix()
    eq_file = (RESOURCES_PATH / "1bpa/EQ_chain.mdp").absolute().as_posix()
    md_file = (RESOURCES_PATH / "1bpa/MD_chain.mdp").absolute().as_posix()
    return {"EM": em_file,
            "EQ": eq_file,
            "MD": md_file}

def get_cationpi_mdp_filenames():
    ""
    em_file = (RESOURCES_PATH / "1bpa/cationpi/EM_chain.mdp").absolute().as_posix()
    eq_file = (RESOURCES_PATH / "1bpa/cationpi/EQ_chain.mdp").absolute().as_posix()
    md_file = (RESOURCES_PATH / "1bpa/cationpi/MD_chain.mdp").absolute().as_posix()
    return {"EM": em_file,
            "EQ": eq_file,
            "MD": md_file}

def get_droplet_mdp_filenames():
    ""
    small_eq_file = (RESOURCES_PATH / "1bpa/droplet/droplet.mdp").absolute().as_posix()
    em_file = (RESOURCES_PATH / "1bpa/droplet/em.mdp").absolute().as_posix()
    large_eq_file = (RESOURCES_PATH / "1bpa/droplet/eq.mdp").absolute().as_posix()
    return {
        "small_EM": em_file,
        "small_EQ": small_eq_file,
        "large_EM": em_file,
        "large_EQ": large_eq_file,
        }

def get_cationpi_droplet_mdp_filenames():
    ""
    small_eq_file = (RESOURCES_PATH / "1bpa/droplet/droplet_cationpi.mdp").absolute().as_posix()
    em_file = (RESOURCES_PATH / "1bpa/droplet/em_cationpi.mdp").absolute().as_posix()
    large_eq_file = (RESOURCES_PATH / "1bpa/droplet/eq_cationpi.mdp").absolute().as_posix()
    return {
        "small_EM": em_file,
        "small_EQ": small_eq_file,
        "large_EM": em_file,
        "large_EQ": large_eq_file,
        }

def get_slab_mdp_filenames():
    ""
    small_eq_file = (RESOURCES_PATH / "1bpa/slab/slab.mdp").absolute().as_posix()
    small_npt_file = (RESOURCES_PATH / "1bpa/slab/slab_npt.mdp").absolute().as_posix()
    em_file = (RESOURCES_PATH / "1bpa/slab/em.mdp").absolute().as_posix()
    large_eq_file = (RESOURCES_PATH / "1bpa/slab/eq.mdp").absolute().as_posix()
    return {
        "small_EM": em_file,
        "small_EQ": small_eq_file,
        "small_EQ_NPT": small_npt_file,
        "large_EM": em_file,
        "large_EQ": large_eq_file,
        }

def get_cationpi_slab_mdp_filenames():
    ""
    small_eq_file = (RESOURCES_PATH / "1bpa/slab/slab_cationpi.mdp").absolute().as_posix()
    small_npt_file = (RESOURCES_PATH / "1bpa/slab/slab_npt_cationpi.mdp").absolute().as_posix()
    em_file = (RESOURCES_PATH / "1bpa/slab/em_cationpi.mdp").absolute().as_posix()
    large_eq_file = (RESOURCES_PATH / "1bpa/slab/eq_cationpi.mdp").absolute().as_posix()
    return {
        "small_EM": em_file,
        "small_EQ": small_eq_file,
        "small_EQ_NPT": small_npt_file,
        "large_EM": em_file,
        "large_EQ": large_eq_file,
        }


def create_nb_forcefieldtable(atomtype_header=True, hydrophobicities=None,
                              charges=None, repulsion=None, alpha=None, hydrophobic_strength=None):
    ""
    if atomtype_header:
        contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
"""
    else:
        contents = ""
    # WRITE SAME-SAME ENERGIES
    A1 = ['A','R','N','D','C','Q','E','G','H','I','L','K','M','F','P','S','T','W','Y','V']
    interaction_list = []
    hp_values = copy.deepcopy(DEFAULT_HP_dict)
    if hydrophobicities is not None:
        hp_values.update(hydrophobicities)
    charge_values = copy.deepcopy(DEFAULT_charge)
    if charges is not None:
        charge_values.update(charges)
    repulsion_values = copy.deepcopy(DEFAULT_REPULSION)
    if repulsion is not None:
        repulsion_values.update(repulsion)
    if alpha is None:
        alpha = DEFAULT_ALPHA
    
    if hydrophobic_strength is None:
        eps_HP = DEFAULT_eps_HP
    else:
        eps_HP = hydrophobic_strength
    for i in A1:
        c6  = eps_HP * ( (hp_values[i]*hp_values[i])**alpha)**0.5
        c12 = repulsion_values[i]

        interaction = '{:s} \t {:s} \t {:d} \t {:d} \t {:s}  \t {:E}  \t {:E} '.format(i, i, mass, charge_values[i], 'A', c6, c12)
        interaction_list.append(interaction)
    
    contents += "\n".join(interaction_list)
    if atomtype_header:
        return contents +"\n\n"
    else:
        return contents

def create_electrostatic_nonbonded_forcefield_table(nb_header=True, electrostatic_interactions=None):
    ""
    if nb_header:
        contents = """
[ nonbond_params ]
; i    j    func   C    A

"""
    else:
        contents=""
    bead_names = ["NP", "E", "D", "K", "R"]
    interaction_list = []
    electrostatic_values = copy.deepcopy(DEFAULT_ELECTROSTATIC_EPSILON_DICT)
    if electrostatic_interactions is not None:
        electrostatic_values.update(electrostatic_interactions)
    for i, bead_i in enumerate(bead_names):
        for j in range(i+1):
            bead_j = bead_names[j]
            if bead_i + bead_j in electrostatic_values.keys():
                interaction = '{:s} \t {:s} \t {:d} \t {:E} \t {:E} '.format(bead_i, bead_j, 1, electrostatic_values[bead_i+bead_j]["C6"], electrostatic_values[bead_i+bead_j]["C12"])
                interaction_list.append(interaction)
    contents += "\n".join(interaction_list)
    return contents

def create_nonbonded_forcefield_pairs_table(nb_header=True,nonbonded_interactions=None):
    ""
    if nb_header:
        contents = """
[ nonbond_params ]
; i    j    func   C    A

"""
    else:
        contents=""
    
    interaction_list = []
    nonbonded_values = {}
    if nonbonded_interactions is not None:
        nonbonded_values.update(nonbonded_interactions)
    bead_names = extract_beadnames(nonbonded_values.keys())
    
    for i, bead_i in enumerate(bead_names):
        for j, bead_j in enumerate(bead_names):
            
            if bead_i + bead_j in nonbonded_values.keys():
                interaction = '{:s} \t {:s} \t {:d} \t {:E} \t {:E} '.format(bead_i, bead_j, 1, nonbonded_values[bead_i+bead_j]["C6"], nonbonded_values[bead_i+bead_j]["C12"])
                interaction_list.append(interaction)
    contents += "\n".join(interaction_list)
    return contents
    
def extract_beadnames(nonbonded_interactions_keys):
    ""
    bead_names = []
    for nb_key in nonbonded_interactions_keys:
        if len(nb_key) ==2:
            bead_names += [nb_key[0], nb_key[1]]
        elif len(nb_key) ==3:
            if nb_key[1] == "N":
                bead_names += [nb_key[0], nb_key[1:]]
            else:
                bead_names += [nb_key[:2], nb_key[2]]
        elif len(nb_key) == 4:
            bead_names += [nb_key[:2], nb_key[2:]]
    return list(sorted(set(bead_names)))

def create_cat_pi_forcefieldtable(atomtype_header=True, nb_header=True,
                                  hydrophobicities=None,charges=None,
                                  repulsion=None,
                                  alpha=None, hydrophobic_strength=None,
                                  electrostatic_pairs=False,
                                  electrostatic_interactions=None,
                                  catpi=None):
    ""
    contents = create_nb_forcefieldtable(atomtype_header=atomtype_header,
                                         hydrophobicities=hydrophobicities,
                                         charges=charges,
                                         repulsion=repulsion,
                                         alpha=alpha,
                                         hydrophobic_strength=hydrophobic_strength)
    contents += create_cat_pi_nonbonded_forcefield_table(nb_header=nb_header,
                                                         catpi_interations=catpi) +"\n"
    if electrostatic_pairs:
        contents += create_electrostatic_nonbonded_forcefield_table(nb_header=False,
                                                                    electrostatic_interactions=electrostatic_interactions) +"\n"
    return contents + "\n"

def create_cat_pi_nonbonded_forcefield_table(nb_header=True, catpi_interations=None):
    ""
    if nb_header:
        contents = """
[ nonbond_params ]
; i    j    func   C    A

"""
    else:
        contents=""
    bead_cation = ["R", "K"]
    bead_aromatic = ["F", "Y", "W"]
    interaction_list = []
    catpi_values = copy.deepcopy(DEFAULT_CATION_PI_EPSILON_DICT)
    if catpi_interations is not None:
        catpi_values.update(catpi_interations)
    for bead_i in bead_cation:
        for bead_j in bead_aromatic:
            interaction = '{:s} \t {:s} \t {:d} \t {:E} \t {:E} '.format(bead_i, bead_j, 1, catpi_values[bead_i+bead_j], catpi_values[bead_i+bead_j])
            interaction_list.append(interaction)
    contents += "\n".join(interaction_list)
    return contents


def get_bonded_table_filenames():
    ""
    angle_files = [file.absolute().as_posix() for file in get_angle_potential_filenames()] 
    dihedral_files = [file.absolute().as_posix() for file in get_dihedral_potential_filenames()] 
    return angle_files + dihedral_files

def get_nonbonded_potential_filename(output_filename, ion_conc, temperature, sigma):
    ""
    onebpatabgen.create_non_bonded_potential_file(output_filename, ion_conc, temperature, sigma)
    return output_filename

def get_cationpipairpotential_filename(output_filename, ion_conc, temperature, rm):
    ""
    onebpatabgen.create_catpi_potential_file(output_filename, ion_conc, temperature, rm)
    return output_filename

def get_angle_potential_filenames():
    """Get tabulated angular potential filenames.

    Returns
    -------
    Path Generator
        Paths for filenames.

    """
    
    return RESOURCES_PATH.glob("1bpatables/table_a*.xvg")

def get_dihedral_potential_filenames():
    ""
    return RESOURCES_PATH.glob("1bpatables/table_d*.xvg")