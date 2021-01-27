# -*- coding: utf-8 -*-
"""
GROMACS simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import pathlib
import bpmsimulator.tablegenerators.onebpanonbondedpotential as onebpatabgen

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

