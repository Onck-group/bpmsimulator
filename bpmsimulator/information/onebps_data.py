# -*- coding: utf-8 -*-
"""
1BPS simulation data.

:Authors:
    Saber Shakibi <sbr-shakibi>
"""

import logging
import pathlib
import bpmsimulator.tablegenerators.onebpanonbondedpotential as onebpatabgen

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"

DEFAULT_CHARGE      = {'SG':0,    'SVG':-1,
               'SN':0,     'SVN':0,
               'SA':0,    'SVA':-1,
               'SS':0,    'SVS':-1,
               'SGU':0,    'SVGU':0,
               'SAU':0,    'SVAU':0,
               'SSU':0,    'SVSU':0}
sigma_Bathe = {'SG':0,    'SVG':0.329,
               'SN':0,     'SVN':0.356,
               'SA':0,    'SVA':0.366,
               'SS':0,    'SVS':0.366}
eps_Bathe   = {'SG':0,    'SVG':0.329,
               'SN':0,     'SVN':0.356,
               'SA':0,    'SVA':0.366,
               'SS':0,    'SVS':0.366}
DEFAULT_MASS    = {'SG':175.116,'SVG':0,
           'SN':203.194,'SVN':0,
           'SA':282.243,     'SVA':0,
           'SS':282.243,     'SVS':0,
           'SGU':175.116,'SVGU':0,
           'SAU':282.243,    'SVAU':0,
           'SSU':282.243,    'SVSU':0} # Masses for C4S and C6S should be specified.
PARTICLE_TYPE   = {'SG':'A',    'SVG':'V',
           'SN':'A',     'SVN':'V',
           'SA':'A',    'SVA':'V',
           'SS':'A',    'SVS':'V',
           'SGU':'A', 'SVGU':'V',
                      'SAU':'A',    'SVAU':'V',
                      'SSU':'A',    'SVSU':'V'}

DEFAULT_C6 = {'SG':0,    'SVG':5.0,
               'SN':0,     'SVN':5.,
               'SA':0,    'SVA':5.,
               'SS':0,    'SVS':5.,
               'SGU':0,    'SVGU':5.,
               'SAU':0,    'SVAU':5.,
               'SSU':0,    'SVSU':5.}
DEFAULT_C12 = {'SG':0,    'SVG':5.,
               'SN':0,     'SVN':5.,
               'SA':0,    'SVA':5.,
               'SS':0,    'SVS':5.,
               'SGU':0,    'SVGU':5.,
               'SAU':0,    'SVAU':5.,
               'SSU':0,    'SVSU':5.}

# Letters U show uncharged versions of monomsaccharides G,A and S without change used
# for approximating other polysaccharides.

# The names start with an "S" to make compatibility with 1BPA and other models easier
# The second letter (G,N,A or S) is important as it is used in the code to distinguish between 
# different bond, angle and dihedral potentials.

sigma_Ghavami   = 0.384 #nm
epsilonij_Ghavami = 5.000 #kJ/mol
epsilon_Ghavami = 0.174
alpha = 0.15
eps_hp = 6.5 #kJ/mol

bl        = 0.525	#nm 			Bond length between two glycosidic oxygens.
K_b	      = 8038  	#kJ/mol/nm^2 	Spring constant of said bond taken from 1BPA.

e_0 = 8.85418781*10**-12 #Permittivity in SI units.

EQUILIBRIUM_BOND_LENGTHS = {  # nm
    "GN": 0.56 ,
    "NG": 0.49 ,
    "GA": 0.56 ,
    "AG": 0.49 ,
    "GS": 0.56 ,
    "SG": 0.49 ,
    "glycosylation": 0.24}


Angle_tabulated_potentials = {
    "NGN": 41,
    "GNG": 42,
    "AGA": 43,
    "GAG": 44,
    "SGS": 45,
    "GSG": 46,
    "NGG": 47,
    "AGG": 47,
    "SGG": 47}  # Number of the tables table_a*.vxg and the angles they correspond

Dihedral_tabulated_potentials = {
    "NGNG": 41,
    "GNGN": 42,
    "AGAG": 43,
    "GAGA": 44,
    "SGSG": 45,
    "GSGS": 46,
    "GNGG": 47,
    "GAGG": 48,
    "GSGG": 49}  # Number of the tables table_d*.vxg and the angles they correspond

Name_dic_3to1={
    "GCU": "SG",
    "NAG": "SN",
    "ASG": "SA",
    "NG6": "SS"} # Mapping from three letter names to one letter names

Name_dic_1to3={
    "SG": "GCU",
    "SN": "NAG",
    "SA": "ASG",
    "SS": "NG6",
    "SZ": "GCU",
    "SY": "ASG",
    "SX": "NG6"
    } # Mapping from one letter names to three letter names

Atom_name_dic_to1={
    "SGU":"Z",
    "SAU":"Y",
    "SSU":"X",
    "SG" :"G",
    "SN" :"N",
    "SA" :"A",
    "SS" :"S"}#mapping atom names of beads to one letter code including uncharged beads.


def get_mdp_filenames():
    ""
    em_file = (RESOURCES_PATH / "1bps/EM_chain.mdp").absolute().as_posix()
    eq_file = (RESOURCES_PATH / "1bps/EQ_chain.mdp").absolute().as_posix()
    md_file = (RESOURCES_PATH / "1bps/MD_chain.mdp").absolute().as_posix()
    return {"EM": em_file,
            "EQ": eq_file,
            "MD": md_file}


def create_nb_forcefieldtable(atomtype_header=True,
                              mass=None,
                              charge=None,
                              ptype=None,
                              c6=None,
                              c12=None):
    ""
    if atomtype_header:
        contents = """[ atomtypes ]
;name   mass  charge ptype        sigma             epsilon
"""
    else:
        contents = ""
    # WRITE SAME-SAME ENERGIES
    A1 = ['SG',
          'SN','SA','SS','SVG','SVN','SVA','SVS',
          'SGU','SAU','SSU','SVGU','SVAU','SVSU']
    if mass is None:
        mass = DEFAULT_MASS
    if charge is None:
        charge = DEFAULT_CHARGE
    if ptype is None:
        ptype = PARTICLE_TYPE
    if c6 is None:
        c6 = DEFAULT_C6
    if c12 is None:
        c12 = DEFAULT_C12
    interaction_list = []
    for i in A1:
        interaction = '{:s} \t {:s} \t {:.3f} \t {:d} \t {:s}  \t {:E}  \t {:E}'.format(i, i, mass[i], charge[i], ptype[i], c6[i], c12[i])
        interaction_list.append(interaction)
    
    contents += "\n".join(interaction_list)
    if atomtype_header:
        return contents + "\n\n"
    else:
        return contents
def get_bonded_table_filenames():
    ""
    angle_files = [file.absolute().as_posix() for file in get_angle_potential_filenames()] 
    dihedral_files = [file.absolute().as_posix() for file in get_dihedral_potential_filenames()] 
    return angle_files + dihedral_files


def get_angle_potential_filenames():
    """Get tabulated angular potential filenames.

    Returns
    -------
    Path Generator
        Paths for filenames.

    """
    
    return list(RESOURCES_PATH.glob("1bpstables/table_a*.xvg"))

def get_dihedral_potential_filenames():
    ""
    return list(RESOURCES_PATH.glob("1bpstables/table_d*.xvg"))
