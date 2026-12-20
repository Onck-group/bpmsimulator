# -*- coding: utf-8 -*-
"""
Merged forcefield simulation data.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import copy
from bpmsimulator.information import (
    onebpadata, threebpndata, onebps_data, crowderdata
)


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


V2_parameters = {
    "hydrophobicities": {**onebpadata.DEFAULT_HP_DICT_V2,
                         **threebpndata.NA_1BPA_HYDROPHOBICITIES,
                         },
    "charges": {**onebpadata.DEFAULT_CHARGE,
                         **threebpndata.BEAD_CHARGES},
    "repulsions": {**onebpadata.STANDARD_V2_REPULSION,
                   **threebpndata.STANDARD_V2_NA_1BPA_REPULSIONS},
    "alpha": onebpadata.DEFAULT_ALPHA_V2,
    "hydrophobic_strength": onebpadata.DEFAULT_eps_HP_v2,
    "electrostatic_pairs": True,
    "electrostatic_interactions": onebpadata.create_electrostatic_dict(beads=["R", "K", "D", "E", "NP", "FR", "FK", "FD", "FE", ],
                                                                       eps_value=onebpadata.eps_rep_v2),
    "nonbonded_pairs": True,
    "nonbonded_interactions": onebpadata.create_nonbonded_pairs_dict(eps_value=onebpadata.eps_rep_v2),
    "catpi": onebpadata.DEFAULT_CATION_PI_EPSILON_DICT_V2,
    "nucleotide_catpi": False,
    "r_catpi": onebpadata.r_catpi_v2,
}


V2_1_parameters = {
    "hydrophobicities": {**onebpadata.DEFAULT_HP_DICT_V2_1,
                         **threebpndata.NA_1BPA_HYDROPHOBICITIES,
                         **crowderdata.CROWDER_BEAD_HYDROPHOBICITIES
                         },
    "charges": {**onebpadata.DEFAULT_CHARGE,
                         **threebpndata.BEAD_CHARGES,
                         **crowderdata.BEAD_CHARGES},
    "repulsions": {**onebpadata.STANDARD_V2_REPULSION,
                   **threebpndata.STANDARD_V2_NA_1BPA_REPULSIONS,
                   **crowderdata.STANDARD_V2_REPULSION},
    "alpha": onebpadata.DEFAULT_ALPHA_V2,
    "hydrophobic_strength": onebpadata.DEFAULT_eps_HP_v2,
    "electrostatic_pairs": True,
    "electrostatic_interactions": onebpadata.create_electrostatic_dict(beads=["R", "K", "D", "E", "NP", "FR", "FK", "FD", "FE", ],
                                                                       eps_value=onebpadata.eps_rep_v2),
    "nonbonded_pairs": True,
    "nonbonded_interactions": {**onebpadata.create_nonbonded_pairs_dict(eps_value=onebpadata.eps_rep_v2),
                               **onebpadata.DEFAULT_AROMATIC_INTERACTION_DICT_V2_1},
    "catpi": onebpadata.DEFAULT_CATION_PI_EPSILON_DICT_V2,
    "nucleotide_catpi": False,
    "r_catpi": onebpadata.r_catpi_v2,
}


V2_2_parameters = {
    "hydrophobicities": {**onebpadata.DEFAULT_HP_DICT_V2_2,
                         **threebpndata.NA_1BPA_HYDROPHOBICITIES,
                         **crowderdata.CROWDER_BEAD_HYDROPHOBICITIES
                         },
    "charges": {**onebpadata.DEFAULT_CHARGE,
                         **threebpndata.BEAD_CHARGES,
                         **crowderdata.BEAD_CHARGES},
    "repulsions": {**onebpadata.STANDARD_V2_REPULSION,
                   **threebpndata.STANDARD_V2_NA_1BPA_REPULSIONS,
                   **crowderdata.STANDARD_V2_REPULSION},
    "alpha": onebpadata.DEFAULT_ALPHA_V2_2,
    "hydrophobic_strength": onebpadata.DEFAULT_eps_HP_v2,
    "electrostatic_pairs": True,
    "electrostatic_interactions": onebpadata.create_electrostatic_dict(beads=["R", "K", "D", "E", "NP", "FR", "FK", "FD", "FE", ],
                                                                       eps_value=onebpadata.eps_rep_v2),
    "nonbonded_pairs": True,
    "nonbonded_interactions": {**onebpadata.create_nonbonded_pairs_dict(eps_value=onebpadata.eps_rep_v2),
                               **onebpadata.DEFAULT_AROMATIC_INTERACTION_DICT_V2_2},
    "catpi": onebpadata.DEFAULT_CATION_PI_EPSILON_DICT_V2_2,
    "nucleotide_catpi": False,
    "r_catpi": onebpadata.r_catpi_v2,
}