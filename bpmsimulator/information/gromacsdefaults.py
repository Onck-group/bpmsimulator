# -*- coding: utf-8 -*-
"""
GROMACS simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import copy

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


BBexc     = 3		# 				Number of neighbour exclusions.

nbfunc	  = 1		# 1 = Use LJ-like potential (c6, c12). 2 = Use Buckingham-like potential. Set this to 1.0.
comb_rule = 1		# Mixing rule. 1 = intepret c6 and c12 directly. Set this to 1.0.
gen_pairs = 'no'	# Should be set to no.
fudgeLJ   = 1.0		# Hoax factor. Set this to 1.0.
fudgeQQ   = 1.0		# Hoax factor. Set this to 1.0.

TOP_DEFAULTS = {"nbfunc": nbfunc,
                "comb_rule":comb_rule,
                "gen_pairs":gen_pairs,
                "fudgeLJ":fudgeLJ,
                "fudgeQQ":fudgeQQ}

ENERGY_MINIMISATION_DEFAULTS = {"integrator":"steep",
                                "emtol":1,
                                "emstep":0.002,
                                "timestep":0.02,
                                "nsteps":500000,
                                "commmode":"Linear", 
                                "nstcomm":1,
                                "nstxout":200,
                                "nstvout":0,
                                "nstfout":0,
                                "cutoffscheme":"group",
                                "nstlist":15,
                                "ns_type":"grid",
                                "pbc":"xyz",
                                "rlist":2.5,
                                "coulombtype":"User",
                                "rcoulomb":2.5,
                                "epsilon_r":80,
                                "vdw_type":"User",
                                "rvdw":2.5,
                                "ld_seed":-1,
                                "Tcouple":"nose-hoover",
                                "tc_grps":"SYSTEM",
                                "tau_t":10,
                                "ref_t":300,
                                "gen_vel":"yes",
                                "gen_temp":300,
                                "gen_seed":-1,
                                "table_extension":3,
                                }

EQUILBRATION_DEFAULTS = {"integrator":"sd",
                                "timestep":0.02,
                                "nsteps":50000,
                                "commmode":"none", 
                                "nstcomm":1,
                                "nstxout":500,
                                "nstvout":0,
                                "nstfout":0,
                                "cutoffscheme":"group",
                                "nstlist":50,
                                "ns_type":"grid",
                                "pbc":"xyz",
                                "rlist":2.5,
                                "coulombtype":"User",
                                "rcoulomb":2.5,
                                "epsilon_r":80,
                                "vdw_type":"User",
                                "rvdw":2.5,
                                "ld_seed":-1,
                                "Tcouple":"nose-hoover",
                                "tc_grps":"SYSTEM",
                                "tau_t":100,
                                "ref_t":300,
                                "gen_vel":"yes",
                                "gen_temp":300,
                                "gen_seed":-1,
                                "table_extension":3,
                                }

PRODUCTION_DEFAULTS = {"integrator":"sd",
                                "timestep":0.02,
                                "nsteps":125000001,
                                "commmode":"none", 
                                "nstcomm":1,
                                "nstxout":2500,
                                "nstvout":0,
                                "nstfout":0,
                                "cutoffscheme":"group",
                                "nstlist":15,
                                "ns_type":"grid",
                                "pbc":"xyz",
                                "rlist":2.5,
                                "coulombtype":"User",
                                "rcoulomb":2.5,
                                "epsilon_r":80,
                                "vdw_type":"User",
                                "rvdw":2.5,
                                "ld_seed":-1,
                                "Tcouple":"nose-hoover",
                                "tc_grps":"SYSTEM",
                                "tau_t":10,
                                "ref_t":300,
                                "gen_vel":"yes",
                                "gen_temp":300,
                                "gen_seed":-1,
                                "table_extension":3,
                                }


THREEBPN_DEFAULTS = {"timestep":0.020,
                      "tau_t":10.0, 
                      }

CATION_PI_DEFAULT_ENERGY_GROUPS = {"energygrps":"CHAIN RK FYW",
                                   "energy_group_table": "RK FYW"}

PRESSURE_SLAB_DEFAULTS = {
    "pcoupl": "Berendsen",
    "pcoupltype":  "anisotropic",
    "tau-p":     10,
    "ref-p" :    "0 0 1 0 0 0",
    "compressibility" :   "0 0 4.5e-5 0 0 0",

    }

PRESSURE_DROPLET_DEFAULTS = {
    "pcoupl": "Berendsen",
    "pcoupltype":  "isotropic",
    "tau-p":     10,
    "ref-p" :    "1", #Only 1 value needed for isotropic coupling
    "compressibility" :   "4.5e-5",
    }

DROPLET_SMALL_EM_DEFAULTS = copy.deepcopy(ENERGY_MINIMISATION_DEFAULTS)
DROPLET_SMALL_EM_DEFAULTS.update({"emtol":10.0,
                                  "emstep":0.005,})
DROPLET_SMALL_EQ_DEFAULTS = copy.deepcopy(EQUILBRATION_DEFAULTS)
DROPLET_SMALL_EQ_DEFAULTS.update({"nsteps":25000000,
                                "nstxout":25000,})
DROPLET_SMALL_EQ_WITH_NPT_DEFAULTS = copy.deepcopy(EQUILBRATION_DEFAULTS)
DROPLET_SMALL_EQ_WITH_NPT_DEFAULTS.update({"nsteps":25000,
                                "nstxout":25000,})
DROPLET_SMALL_NPT_EQ_DEFAULTS = copy.deepcopy(EQUILBRATION_DEFAULTS)
DROPLET_SMALL_NPT_EQ_DEFAULTS.update({"nsteps":25000000,
                                "nstxout":25000,
                                **copy.deepcopy(PRESSURE_DROPLET_DEFAULTS)})
DROPLET_LARGE_EM_DEFAULTS = copy.deepcopy(DROPLET_SMALL_EM_DEFAULTS)
DROPLET_LARGE_EQ_DEFAULTS = copy.deepcopy(EQUILBRATION_DEFAULTS)
DROPLET_LARGE_EQ_DEFAULTS.update({"nsteps":150000000,
                                "nstxout":5000,})

SLAB_SMALL_EM_DEFAULTS = copy.deepcopy(DROPLET_SMALL_EM_DEFAULTS)
SLAB_SMALL_EQ_DEFAULTS = copy.deepcopy(DROPLET_SMALL_EQ_DEFAULTS)
SLAB_SMALL_EQ_DEFAULTS.update({"nsteps":25000,
                                "nstxout":25000,})
SLAB_SMALL_NPT_DEFAULTS = copy.deepcopy(SLAB_SMALL_EQ_DEFAULTS)
SLAB_SMALL_NPT_DEFAULTS.update({"nsteps":25000000,
                                "nstxout":25000,
                                **copy.deepcopy(PRESSURE_SLAB_DEFAULTS)})
SLAB_LARGE_EM_DEFAULTS = copy.deepcopy(DROPLET_LARGE_EM_DEFAULTS)
SLAB_LARGE_EQ_DEFAULTS = copy.deepcopy(DROPLET_LARGE_EQ_DEFAULTS)