# -*- coding: utf-8 -*-
"""
1BPA simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import copy
import bpmsimulator.information.aainformation as aainformation
import bpmsimulator.tablegenerators.onebpanonbondedpotential as onebpatabgen

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"


bl = 0.38  # nm 			Bond length between two beads (0.38 is carbon-carbon bond length).
K_b = 8038  # kJ/nm^2/mol 	Spring constant of said bond.


DEFAULT_eps_HP_v1 = 13  # kJ/mol
eps_rep_v1 = 10  # kJ/mol
DEFAULT_ALPHA_V1 = 0.27  # Free parameter
DEFAULT_eps_HP_v2 = 6.5  # kJ/mol
eps_rep_v2 = 5  # kJ/mol
DEFAULT_ALPHA_V2 = 0.15
mass = 124  # Da 			Average residue mass.
sigma = 0.60  # nm 			Average bead diameter.

e_0 = 8.85418781 * 10**-12  # Permittivity in SI units.
z = 0.25  # nm
S_s = 80

BEAD_MASS = {
    "A": 71,
    "R": 156,
    "N": 114,
    "D": 115,
    "C": 103,
    "E": 129,
    "Q": 128,
    "G": 57,
    "H": 137,
    "I": 113,
    "L": 113,
    "K": 128,
    "M": 131,
    "F": 147,
    "P": 97,
    "S": 87,
    "T": 101,
    "W": 186,
    "Y": 163,
    "V": 99,
    "O": 237,
    "U": 150,
}

DEFAULT_UNFOLDED_CHARGE = {
    "A": 0,
    "R": 1,
    "N": 0,
    "D": -1,
    "C": 0,
    "Q": 0,
    "E": -1,
    "G": 0,
    "H": 0,
    "I": 0,
    "L": 0,
    "K": 1,
    "M": 0,
    "F": 0,
    "P": 0,
    "S": 0,
    "T": 0,
    "W": 0,
    "Y": 0,
    "V": 0,
}

DEFAULT_FOLDED_CHARGE = {
    f"F{name}": value for name, value in DEFAULT_UNFOLDED_CHARGE.items()
}

DEFAULT_CHARGE = {
    **DEFAULT_UNFOLDED_CHARGE,
    **DEFAULT_FOLDED_CHARGE,
}

DEFAULT_HP_dict = {
    "A": 0.70,
    "R": 0.005,
    "N": 0.33,
    "D": 0.005,
    "C": 0.68,
    "Q": 0.64,
    "E": 0.005,
    "G": 0.41,
    "H": 0.53,
    "I": 0.98,
    "L": 1.00,
    "K": 0.005,
    "M": 0.78,
    "F": 1.00,
    "P": 0.65,
    "S": 0.45,
    "T": 0.51,
    "W": 0.96,
    "Y": 0.82,
    "V": 0.94,
}


DEFAULT_UNFOLDED_HP_DICT_V2 = {
    "A": 0.7,
    "R": 0.01,
    "N": 0.28,
    "D": 0.005,
    "C": 0.68,
    "Q": 0.55,
    "E": 0.005,
    "G": 0.45,
    "H": 0.56,
    "I": 0.98,
    "L": 1.0,
    "K": 0.01,
    "M": 0.78,
    "F": 1.0,
    "P": 0.67,
    "S": 0.44,
    "T": 0.43,
    "W": 0.95,
    "Y": 0.95,
    "V": 0.94,
}

DEFAULT_UNFOLDED_HP_DICT_V2_1 = {
    "A": 0.7,
    "R": 0.01,
    "N": 0.28,
    "D": 0.005,
    "C": 0.68,
    "Q": 0.4,
    "E": 0.005,
    "G": 0.45,
    "H": 0.56,
    "I": 0.98,
    "L": 1.0,
    "K": 0.01,
    "M": 0.78,
    "F": 0.80,
    "P": 0.67,
    "S": 0.42,
    "T": 0.43,
    "W": 0.80,
    "Y": 0.55,
    "V": 0.94,
}

DEFAULT_FOLDED_HP_DICT_V2 = {
    f"F{name}": 0.7 ** (1 / DEFAULT_ALPHA_V2) * value
    for name, value in DEFAULT_UNFOLDED_HP_DICT_V2.items()
}

DEFAULT_FOLDED_HP_DICT_V2_1 = {
    f"F{name}": 0.7 ** (1 / DEFAULT_ALPHA_V2) * value
    for name, value in DEFAULT_UNFOLDED_HP_DICT_V2_1.items()
}

DEFAULT_HP_DICT_V2 = {
    **DEFAULT_UNFOLDED_HP_DICT_V2,
    **DEFAULT_FOLDED_HP_DICT_V2,
}

DEFAULT_HP_DICT_V2_1 = {
    **DEFAULT_UNFOLDED_HP_DICT_V2_1,
    **DEFAULT_FOLDED_HP_DICT_V2_1,
}

STANDARD_V1_REPULSION = {key: eps_rep_v1 for key in aainformation.RES_LIB.keys()}

STANDARD_V2_REPULSION = {
    **{key: eps_rep_v1 / 2.0 for key in aainformation.RES_LIB.keys()},
    **{f"F{key}": 0.7 * eps_rep_v1 / 2.0 for key in aainformation.RES_LIB.keys()},
}

DEFAULT_CATION_PI_EPSILON_DICT_V1 = {  # kJ/mol
    "RF": 4.3,
    "RY": 5.0,
    "RW": 6.7,
    "KF": 1.79,
    "KY": 3.13,
    "KW": 4.26,
}

DEFAULT_CATION_PI_EPSILON_DICT_V2 = {
    **{pair: value + 2.0 for pair, value in DEFAULT_CATION_PI_EPSILON_DICT_V1.items()},
    **{
        f"F{pair[0]}{pair[1]}": value + 2.0
        for pair, value in DEFAULT_CATION_PI_EPSILON_DICT_V1.items()
    },
    **{
        f"{pair[0]}F{pair[1]}": value + 2.0
        for pair, value in DEFAULT_CATION_PI_EPSILON_DICT_V1.items()
    },
    **{
        f"F{pair[0]}F{pair[1]}": value + 2.0
        for pair, value in DEFAULT_CATION_PI_EPSILON_DICT_V1.items()
    },
}


def create_electrostatic_dict(
    beads=["R", "K", "D", "E", "FR", "FK", "FD", "FE"], eps_value=eps_rep_v1
):
    """"""
    epairs_dict = {}
    for i, bead1 in enumerate(beads):
        for j in range(i, len(beads)):
            epairs_dict[f"{bead1}{beads[j]}"] = {"C6": eps_value, "C12": eps_value}

    return epairs_dict



def create_nonbonded_pairs_dict(
    neutral_beads=["G", "S", "Q"],
    ionic_beads=[
        "R",
        "K",
        "D",
        "E",
    ],
    eps_value=eps_rep_v1,
):
    """"""

    npairs_dict = {}
    for neutral_res in neutral_beads:
        npairs_dict.update(
            {
                f"{ion_res}{neutral_res}": {"C6": eps_value, "C12": eps_value}
                for ion_res in ionic_beads
            }
        )

    return npairs_dict

def aromatic_parameter_calculation(c6_data, compute_product=True,eps_rep=eps_rep_v2):
    ""
    aromatic_residues = ["F", "Y", "W", "H", "FF", "FY", "FW", "FH"]
    aromatic_data = {}
    for i, arom_res1 in enumerate(aromatic_residues):
        for j in range(i, len(aromatic_residues)):
            arom_res2 = aromatic_residues[j]
            pair_key = f"{arom_res1}-{arom_res2}"
            if pair_key in c6_data:
                aromatic_data[f"{arom_res1}{arom_res2}"] = {"C6": c6_data[pair_key],
                                                            "C12": eps_rep}
            elif arom_res1 != arom_res2 and compute_product:
                homotypic_product = (c6_data[f"{arom_res1}-{arom_res1}"]*c6_data[f"{arom_res2}-{arom_res2}"])**0.5
                aromatic_data[f"{arom_res1}{arom_res2}"] ={"C6": homotypic_product,
                                                            "C12": eps_rep}
    return aromatic_data

def eps_ij_calc(residue_i, residue_j, scaling,
                hp_values,
                eps_hp,
                alpha):
    ""
    return scaling*eps_hp * ((hp_values[residue_i] * hp_values[residue_j]) ** alpha) ** 0.5


def create_scaled_hydrophobic_pairs_dict(beads_1,
                                         beads_2,
                                         scaling,
                                         hp_values,
                                         eps_hp,
                                         alpha,
                                         eps_rep):
    """"""
    scaled_dict ={}
    for bead_i in beads_1:
        for bead_j in beads_2:
            scaled_dict[f"{bead_i}{bead_j}"] = {"C6":eps_ij_calc(bead_i, bead_j, scaling, hp_values, eps_hp, alpha),
                                                "C12": eps_rep
                                                }
    return scaled_dict
            


STANDARD_V1_ELECTROSTATIC_EPSILON_DICT = create_electrostatic_dict()

STANDARD_V2_ELECTROSTATIC_EPSILON_DICT = create_electrostatic_dict(
    eps_value=eps_rep_v1 / 2.0
)

DEFAULT_AROMATIC_INTERACTION_DICT_V2_1 = aromatic_parameter_calculation({"F-F": 7.5,
       "Y-Y":8.0,
       "W-W":8.5,
       "H-H":6.5,
       "FF-FF": 7.5,
       "FY-FY":8.0,
       "FW-FW":8.5,
       "FH-FH":6.5,
        },compute_product=True)

original_r_catpi = 0.45  # nm Distance for cation-pi interactions in 1BPA-catpi.

r_catpi_v2 = 0.6

V1_parameters = {
    "hydrophobicities": DEFAULT_HP_dict,
    "charges": DEFAULT_UNFOLDED_CHARGE,
    "repulsions": STANDARD_V1_REPULSION,
    "alpha": DEFAULT_ALPHA_V1,
    "hydrophobic_strength": DEFAULT_eps_HP_v1,
    "electrostatic_pairs": False,
    "electrostatic_interactions": None,
    "nonbonded_pairs": False,
    "nonbonded_interactions": None,
    "catpi": DEFAULT_CATION_PI_EPSILON_DICT_V1,
    "nucleotide_catpi": False,
    "r_catpi": original_r_catpi,
}

V2_parameters = {
    "hydrophobicities": DEFAULT_HP_DICT_V2,
    "charges": DEFAULT_CHARGE,
    "repulsions": STANDARD_V2_REPULSION,
    "alpha": DEFAULT_ALPHA_V2,
    "hydrophobic_strength": DEFAULT_eps_HP_v2,
    "electrostatic_pairs": True,
    "electrostatic_interactions": STANDARD_V2_ELECTROSTATIC_EPSILON_DICT,
    "nonbonded_pairs": True,
    "nonbonded_interactions": create_nonbonded_pairs_dict(eps_value=eps_rep_v2),
    "catpi": DEFAULT_CATION_PI_EPSILON_DICT_V2,
    "nucleotide_catpi": False,
    "r_catpi": r_catpi_v2,
}


V2_1_parameters = {
    "hydrophobicities": DEFAULT_HP_DICT_V2_1,
    "charges": DEFAULT_CHARGE,
    "repulsions": STANDARD_V2_REPULSION,
    "alpha": DEFAULT_ALPHA_V2,
    "hydrophobic_strength": DEFAULT_eps_HP_v2,
    "electrostatic_pairs": True,
    "electrostatic_interactions": STANDARD_V2_ELECTROSTATIC_EPSILON_DICT,
    "nonbonded_pairs": True,
    "nonbonded_interactions": {**create_nonbonded_pairs_dict(eps_value=eps_rep_v2),
                               **DEFAULT_AROMATIC_INTERACTION_DICT_V2_1},
    "catpi": DEFAULT_CATION_PI_EPSILON_DICT_V2,
    "nucleotide_catpi": False,
    "r_catpi": r_catpi_v2,
}


def create_nb_forcefieldtable(
    atomtype_header=True,
    hydrophobicities=None,
    charges=None,
    repulsion=None,
    alpha=None,
    hydrophobic_strength=None,
):
    """"""
    if atomtype_header:
        contents = """[ atomtypes ]
;name at.num  mass  charge ptype        c6             c12
"""
    else:
        contents = ""
    # WRITE SAME-SAME ENERGIES
    A1 = [
        "A",
        "R",
        "N",
        "D",
        "C",
        "Q",
        "E",
        "G",
        "H",
        "I",
        "L",
        "K",
        "M",
        "F",
        "P",
        "S",
        "T",
        "W",
        "Y",
        "V",
    ]
    folded_beads = [f"F{res}" for res in A1]
    interaction_list = []
    hp_values = copy.deepcopy(DEFAULT_HP_DICT_V2)
    if hydrophobicities is not None:
        hp_values.update(hydrophobicities)
    charge_values = copy.deepcopy(DEFAULT_CHARGE)
    if charges is not None:
        charge_values.update(charges)
    repulsion_values = copy.deepcopy(STANDARD_V2_REPULSION)
    if repulsion is not None:
        repulsion_values.update(repulsion)
    if alpha is None:
        alpha = DEFAULT_ALPHA_V2

    if hydrophobic_strength is None:
        eps_HP = DEFAULT_eps_HP_v2
    else:
        eps_HP = hydrophobic_strength
    for i in [*A1, *folded_beads]:
        c6 = eps_ij_calc(i, i, 1.0, hp_values, eps_HP, alpha)
        c12 = repulsion_values[i]

        interaction = "{:s} \t {:s} \t {:d} \t {:d} \t {:s}  \t {:E}  \t {:E} ".format(
            i, i, mass, charge_values[i], "A", c6, c12
        )
        interaction_list.append(interaction)

    contents += "\n".join(interaction_list)
    if atomtype_header:
        return contents + "\n\n"
    else:
        return contents


def create_electrostatic_nonbonded_forcefield_table(
    nb_header=True, electrostatic_interactions=None,
    electrostatic_bead_names = ["NP", "E", "D", "K", "R", "FE", "FD", "FK", "FR"],
):
    """"""
    if nb_header:
        contents = """
[ nonbond_params ]
; i    j    func   C    A

"""
    else:
        contents = ""
    bead_names = electrostatic_bead_names
    interaction_list = []
    electrostatic_values = copy.deepcopy(STANDARD_V2_ELECTROSTATIC_EPSILON_DICT)
    if electrostatic_interactions is not None:
        electrostatic_values.update(electrostatic_interactions)
    for i, bead_i in enumerate(bead_names):
        for j in range(i + 1):
            bead_j = bead_names[j]
            if bead_i + bead_j in electrostatic_values.keys():
                interaction = "{:s} \t {:s} \t {:d} \t {:E} \t {:E} ".format(
                    bead_i,
                    bead_j,
                    1,
                    electrostatic_values[bead_i + bead_j]["C6"],
                    electrostatic_values[bead_i + bead_j]["C12"],
                )
                interaction_list.append(interaction)
            elif bead_j + bead_i in electrostatic_values.keys():
                interaction = "{:s} \t {:s} \t {:d} \t {:E} \t {:E} ".format(
                    bead_i,
                    bead_j,
                    1,
                    electrostatic_values[bead_j + bead_i]["C6"],
                    electrostatic_values[bead_j + bead_i]["C12"],
                )
                interaction_list.append(interaction)
    contents += "\n".join(interaction_list)
    return contents


def create_nonbonded_forcefield_pairs_table(
    nb_header=True, nonbonded_interactions=None
):
    """"""
    if nb_header:
        contents = """
[ nonbond_params ]
; i    j    func   C    A

"""
    else:
        contents = ""

    interaction_list = []
    nonbonded_values = {}
    if nonbonded_interactions is not None:
        nonbonded_values.update(nonbonded_interactions)
    bead_names = extract_beadnames(nonbonded_values.keys())

    for i, bead_i in enumerate(bead_names):
        for j, bead_j in enumerate(bead_names):

            if bead_j + bead_i in nonbonded_values.keys() and i<j:
                    continue
            elif bead_i + bead_j in nonbonded_values.keys():
                
                interaction = "{:s} \t {:s} \t {:d} \t {:E} \t {:E} ".format(
                    bead_i,
                    bead_j,
                    1,
                    nonbonded_values[bead_i + bead_j]["C6"],
                    nonbonded_values[bead_i + bead_j]["C12"],
                )
                interaction_list.append(interaction)
    contents += "\n".join(interaction_list)
    return contents


def extract_beadnames(nonbonded_interactions_keys):
    """"""
    bead_names = []
    for nb_key in nonbonded_interactions_keys:
        if len(nb_key) == 2:
            bead_names += [nb_key[0], nb_key[1]]
        elif len(nb_key) == 3:
            if nb_key[1] == "F":# and nb_key[1] in aainformation.RES_LIB.keys():
                bead_names += [nb_key[0], nb_key[1:]]
            elif nb_key[1] == "N":
                bead_names += [nb_key[0], nb_key[1:]]
            else:
                bead_names += [nb_key[:2], nb_key[2]]
        elif len(nb_key) == 4:
            bead_names += [nb_key[:2], nb_key[2:]]
    return list(sorted(set(bead_names)))


def create_cat_pi_forcefieldtable(
    atomtype_header=True,
    nb_header=True,
    hydrophobicities=None,
    charges=None,
    repulsion=None,
    alpha=None,
    hydrophobic_strength=None,
    electrostatic_pairs=False,
    electrostatic_interactions=None,
    catpi=None,
):
    """"""
    contents = create_nb_forcefieldtable(
        atomtype_header=atomtype_header,
        hydrophobicities=hydrophobicities,
        charges=charges,
        repulsion=repulsion,
        alpha=alpha,
        hydrophobic_strength=hydrophobic_strength,
    )
    contents += (
        create_cat_pi_nonbonded_forcefield_table(
            nb_header=nb_header, catpi_interations=catpi
        )
        + "\n"
    )
    if electrostatic_pairs:
        contents += (
            create_electrostatic_nonbonded_forcefield_table(
                nb_header=False, electrostatic_interactions=electrostatic_interactions
            )
            + "\n"
        )
    return contents + "\n"


def create_cat_pi_nonbonded_forcefield_table(nb_header=True, catpi_interations=None):
    """"""
    if nb_header:
        contents = """
[ nonbond_params ]
; i    j    func   C    A

"""
    else:
        contents = ""
    bead_cation = ["R", "K", "FR", "FK"]
    bead_aromatic = ["F", "Y", "W", "FF", "FY", "FW"]
    interaction_list = []
    catpi_values = copy.deepcopy(DEFAULT_CATION_PI_EPSILON_DICT_V2)
    if catpi_interations is not None:
        catpi_values.update(catpi_interations)
    for bead_i in bead_cation:
        for bead_j in bead_aromatic:
            interaction = "{:s} \t {:s} \t {:d} \t {:E} \t {:E} ".format(
                bead_i,
                bead_j,
                1,
                catpi_values[bead_i + bead_j],
                catpi_values[bead_i + bead_j],
            )
            interaction_list.append(interaction)
    contents += "\n".join(interaction_list)
    return contents


def get_bonded_table_filenames():
    """"""
    angle_files = [
        file.absolute().as_posix() for file in get_angle_potential_filenames()
    ]
    dihedral_files = [
        file.absolute().as_posix() for file in get_dihedral_potential_filenames()
    ]
    return angle_files + dihedral_files


def get_nonbonded_potential_filename(output_filename, ion_conc, temperature, sigma):
    """"""
    onebpatabgen.create_non_bonded_potential_file(
        output_filename, ion_conc, temperature, sigma
    )
    return output_filename


def get_cationpipairpotential_filename(output_filename, ion_conc, temperature, rm):
    """"""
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
    """"""
    return RESOURCES_PATH.glob("1bpatables/table_d*.xvg")
