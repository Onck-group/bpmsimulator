# -*- coding: utf-8 -*-
"""
1BPS simulation data.

:Authors:
    Saber Shakibi <sbr-shakibi>
"""

import logging
import pathlib
import bpmsimulator.tablegenerators.onebpsnonbondedpotential as onebpstabgen

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


RESOURCES_PATH = pathlib.Path(__file__).parents[1] / "resources"

#charge      = {'G':0,    'VG':-1,    'N':0,     'VN':0,    'A':0,    'VA':-1,    'C6':0,    'VC6':-1}
charge   = {'G':0,    'VG':0,    'N':0,     'VN':0,    'A':0,    'VA':0,    'C6':0,    'VC6':0} # this is to ignore non-bonded interactions.
#sigma   = {'G':0,    'VG':0.329,    'N':0,     'VN':0.356,    'A':0,    'VA':0.366,    'C6':0,    'VC6':0.366}
sigma   = {'G':0,    'VG':0,    'N':0,     'VN':0,    'A':0,    'VA':0,    'C6':0,    'VC6':0} # this is to ignore non-bonded interactions.
mass    = {'G':159.117,'VG':0,    'N':203.194,'VN':0,    'A':0,    'VA':0,    'C6':0,    'VC6':0} # Masses for C4S and C6S should be specified.
ptype   = {'G':'A',    'VG':'V',    'N':'A',     'VN':'V',    'A':'A',    'VA':'V',    'C6':'A',    'VC6':'V'}

epsilon = 0.6276

bl        = 5.2	#nm 			Bond length between two glycosidic oxygens.
K_b	      = 8038  	#kJ/nm^2/mol 	Spring constant of said bond taken from 1BPA.


mass      = 124			#Da 			Average residue mass.

e_0 = 8.85418781*10**-12 #Permittivity in SI units.


def get_mdp_filenames():
    ""
    em_file = (RESOURCES_PATH / "1bps/EM_chain.mdp").absolute().as_posix()
    eq_file = (RESOURCES_PATH / "1bps/EQ_chain.mdp").absolute().as_posix()
    md_file = (RESOURCES_PATH / "1bps/MD_chain.mdp").absolute().as_posix()
    return {"EM": em_file,
            "EQ": eq_file,
            "MD": md_file}


def create_nb_forcefieldtable():
    ""
    contents = """[ atomtypes ]
;name   mass  charge ptype        sigma             epsilon
"""
    # WRITE SAME-SAME ENERGIES
    A1 = ['G','VG','N','VN','A','VA','C6','VC6']
    interaction_list = []
    for i in A1:
        interaction = '{:s} \t {:s} \t {:d} \t {:d} \t {:s}  \t {:E}  \t {:E} '.format(i, i, mass[i], charge[i], ptype[i], sigma[i], epsilon)
        interaction_list.append(interaction)
    
    contents += "\n".join(interaction_list)
    return contents +"\n\n"

def get_bonded_table_filenames():
    ""
    angle_files = [file.absolute().as_posix() for file in get_angle_potential_filenames()] 
    dihedral_files = [file.absolute().as_posix() for file in get_dihedral_potential_filenames()] 
    return angle_files + dihedral_files

def get_nonbonded_potential_filename(output_filename, ion_conc, temperature, sigma):
    ""
    onebpatabgen.create_non_bonded_potential_file(output_filename, ion_conc, temperature, sigma)
    return output_filename

def get_angle_potential_filenames():
    """Get tabulated angular potential filenames.

    Returns
    -------
    Path Generator
        Paths for filenames.

    """
    
    return RESOURCES_PATH.glob("1bpstables/table_a*.xvg")

def get_dihedral_potential_filenames():
    ""
    return RESOURCES_PATH.glob("1bpstables/table_d*.xvg")