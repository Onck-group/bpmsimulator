# -*- coding: utf-8 -*-
"""
MDP file maker for all simulation steps.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import copy
import bpmsimulator.gromacs.mdpfilewriter as mdpfilewriter
import bpmsimulator.information.gromacsdefaults as gromacsdefaults

logging.basicConfig()
# LOGGER for debugging operations
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)
# LOGGER for information from processing simulation
STATUS_LOGGER = logging.getLogger("Calculation status")
STATUS_LOGGER.setLevel(logging.INFO)


def process_mdp_data(sim_type, input_type, **kwargs):
    """

    Parameters
    ----------
    sim_type : str
        Simulation type.
    input_type : str
        single molecule structure input type.
    mdpsettings : dict, OPTIONAL
        Dictionary of settings for each MDP type. Only used value of kwargs.

    Returns
    -------
    dict
        MDP type:filename for single molecule simulations, or None if no values
        or settings are given.

    """
    if "mdpfiles" in kwargs.keys():
        STATUS_LOGGER.info("MDP file have been specified")
        return kwargs["mdpfiles"]
    else:
        # TODO logic
        STATUS_LOGGER.info("No MDP files set. Generating MDP files")
        LOGGER.info(f"{kwargs.get('mdpsettings')}")
        if kwargs.get("protein_type", "1BPA") == "1BPAcatpi" or kwargs.get(
            "cationpi", False
        ):
            cationpi = True
        else:
            cationpi = False

        return create_mdp_files(
            sim_type,
            kwargs.get("mdpsettings", {}),
            cationpi=cationpi,
            temperature=kwargs.get("temperature", 300),
        )


def create_mdp_files(sim_type, mdpsettings, cationpi=False, temperature=None):
    """Create MDP files based on sim_type using given settings

    Parameters
    ----------
    sim_type : str
        Simulation type.
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for single molecule simulations.

    """
    sim_type = sim_type.lower()
    temperature = 300 if temperature is None else temperature
    if sim_type == "singlemol":
        return create_single_mol_mdp_files(
            mdpsettings, cationpi=cationpi, temperature=temperature
        )
    elif sim_type == "droplet":
        return create_droplet_with_npt_mdp_files(
            mdpsettings, cationpi=cationpi, temperature=temperature
        )
    elif sim_type == "droplet_no_npt":
        return create_droplet_no_npt_mdp_files(
            mdpsettings, cationpi=cationpi, temperature=temperature
        )
    elif sim_type == "slab":
        return create_slab_mdp_files(
            mdpsettings, cationpi=cationpi, temperature=temperature
        )
    elif sim_type == "video":
        return create_video_mdp_files(
            mdpsettings, cationpi=cationpi, temperature=temperature
        )
    elif sim_type == "lifetime":
        return create_lifetime_mdp_files(
            mdpsettings, cationpi=cationpi, temperature=temperature
        )


def create_single_mol_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for single molecule simulations.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for single molecule simulations.

    """
    temperature = 300 if temperature is None else temperature
    small_em = copy.deepcopy(gromacsdefaults.ENERGY_MINIMISATION_DEFAULTS)
    small_em.update(mdpsettings.get("EM", {}))
    small_em.update({"ref_t": mdpsettings.get("EM", {}).get("ref_t", temperature)})
    em_file = mdpfilewriter.create_energyminisation_mdp_file(
        "EM_chain.mdp", cationpi=cationpi, **small_em
    )
    small_eq = copy.deepcopy(gromacsdefaults.EQUILBRATION_DEFAULTS)
    small_eq.update(mdpsettings.get("EQ", {}))
    small_eq.update({"ref_t": mdpsettings.get("EQ", {}).get("ref_t", temperature)})
    eq_file = mdpfilewriter.create_equilibration_mdp_file(
        "EQ_chain.mdp", cationpi=cationpi, **small_eq
    )
    md = copy.deepcopy(gromacsdefaults.PRODUCTION_DEFAULTS)
    md.update(mdpsettings.get("MD", {}))
    md.update({"ref_t": mdpsettings.get("MD", {}).get("ref_t", temperature)})
    md_file = mdpfilewriter.create_mdproduction_mdp_file(
        "MD_chain.mdp", cationpi=cationpi, **md
    )

    return {"EM": em_file, "EQ": eq_file, "MD": md_file}


def create_droplet_no_npt_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for droplet simulations without NPT step.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for droplet simulations.

    """
    temperature = 300 if temperature is None else temperature
    small_em = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_EM_DEFAULTS)
    small_em.update(mdpsettings.get("small_EM", {}))
    small_em.update(
        {"ref_t": mdpsettings.get("small_EM", {}).get("ref_t", temperature)}
    )
    small_eq = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_EQ_DEFAULTS)
    small_eq.update(mdpsettings.get("small_EQ", {}))
    small_eq.update(
        {"ref_t": mdpsettings.get("small_EQ", {}).get("ref_t", temperature)}
    )
    small_em_file = mdpfilewriter.create_energyminisation_mdp_file(
        "small_EM.mdp", cationpi=cationpi, **small_em
    )
    small_eq_file = mdpfilewriter.create_equilibration_mdp_file(
        "small_EQ.mdp", cationpi=cationpi, **small_eq
    )
    large_em = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EM_DEFAULTS)
    large_em.update(mdpsettings.get("large_EM", {}))
    large_em.update(
        {"ref_t": mdpsettings.get("large_EM", {}).get("ref_t", temperature)}
    )
    large_em_file = mdpfilewriter.create_energyminisation_mdp_file(
        "large_EM.mdp", cationpi=cationpi, **large_em
    )
    large_eq = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EQ_DEFAULTS)
    large_eq.update(mdpsettings.get("large_EQ", {}))
    large_eq.update(
        {"ref_t": mdpsettings.get("large_EQ", {}).get("ref_t", temperature)}
    )
    large_eq_file = mdpfilewriter.create_mdproduction_mdp_file(
        "large_EQ.mdp", cationpi=cationpi, **large_eq
    )
    return {
        "small_EM": small_em_file,
        "small_EQ": small_eq_file,
        "large_EM": large_em_file,
        "large_EQ": large_eq_file,
    }


def create_droplet_with_npt_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for droplet simulations with NPT step.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for droplet simulations.

    """
    temperature = 300 if temperature is None else temperature
    small_em = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_EM_DEFAULTS)
    small_em.update(mdpsettings.get("small_EM", {}))
    small_em.update(
        {"ref_t": mdpsettings.get("small_EM", {}).get("ref_t", temperature)}
    )
    small_eq = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_EQ_WITH_NPT_DEFAULTS)
    small_eq.update(mdpsettings.get("small_EQ", {}))
    small_eq.update(
        {"ref_t": mdpsettings.get("small_EQ", {}).get("ref_t", temperature)}
    )
    small_eq_npt = copy.deepcopy(gromacsdefaults.DROPLET_SMALL_NPT_EQ_DEFAULTS)
    small_eq_npt.update(mdpsettings.get("small_EQ_NPT", {}))
    small_eq_npt.update(
        {"ref_t": mdpsettings.get("small_EQ_NPT", {}).get("ref_t", temperature)}
    )
    LOGGER.debug(
        f"small_em:{small_em} \n small_eq: {small_eq} \n small_eq_npt: {small_eq_npt}"
    )
    LOGGER.info("Create small EM")
    small_em_file = mdpfilewriter.create_energyminisation_mdp_file(
        "small_EM.mdp", cationpi=cationpi, **small_em
    )
    LOGGER.info("Create small EQ")
    small_eq_file = mdpfilewriter.create_equilibration_mdp_file(
        "small_EQ.mdp", cationpi=cationpi, **small_eq
    )
    LOGGER.info("Create small EQ NPT")
    small_eq_npt_file = mdpfilewriter.create_equilibration_mdp_file(
        "small_EQ_NPT.mdp", cationpi=cationpi, pressure=True, **small_eq_npt
    )
    large_em = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EM_DEFAULTS)
    large_em.update(mdpsettings.get("large_EM", {}))
    large_em.update(
        {"ref_t": mdpsettings.get("large_EM", {}).get("ref_t", temperature)}
    )
    large_em_file = mdpfilewriter.create_energyminisation_mdp_file(
        "large_EM.mdp", cationpi=cationpi, **large_em
    )
    large_eq = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EQ_DEFAULTS)
    large_eq.update(mdpsettings.get("large_EQ", {}))
    large_eq.update(
        {"ref_t": mdpsettings.get("large_EQ", {}).get("ref_t", temperature)}
    )
    large_eq_file = mdpfilewriter.create_mdproduction_mdp_file(
        "large_EQ.mdp", cationpi=cationpi, **large_eq
    )
    return {
        "small_EM": small_em_file,
        "small_EQ": small_eq_file,
        "small_EQ_NPT": small_eq_npt_file,
        "large_EM": large_em_file,
        "large_EQ": large_eq_file,
    }


def create_slab_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for droplet simulations.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for droplet simulations.

    """
    temperature = 300 if temperature is None else temperature
    small_em = copy.deepcopy(gromacsdefaults.SLAB_SMALL_EM_DEFAULTS)
    small_em.update(mdpsettings.get("small_EM", {}))
    small_em.update(
        {"ref_t": mdpsettings.get("small_EM", {}).get("ref_t", temperature)}
    )
    small_em_file = mdpfilewriter.create_energyminisation_mdp_file(
        "small_EM.mdp", cationpi=cationpi, **small_em
    )
    small_eq = copy.deepcopy(gromacsdefaults.SLAB_SMALL_EQ_DEFAULTS)
    small_eq.update(mdpsettings.get("small_EQ", {}))
    small_eq.update(
        {"ref_t": mdpsettings.get("small_EQ", {}).get("ref_t", temperature)}
    )
    small_eq_file = mdpfilewriter.create_equilibration_mdp_file(
        "small_EQ.mdp", cationpi=cationpi, **small_eq
    )
    small_eq_npt = copy.deepcopy(gromacsdefaults.SLAB_SMALL_NPT_DEFAULTS)
    small_eq_npt.update(mdpsettings.get("small_EQ_NPT", {}))
    small_eq_npt.update(
        {"ref_t": mdpsettings.get("small_EQ_NPT", {}).get("ref_t", temperature)}
    )
    small_eq_npt_file = mdpfilewriter.create_equilibration_mdp_file(
        "small_EQ_NPT.mdp", cationpi=cationpi, **small_eq_npt, pressure=True
    )
    large_em = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EM_DEFAULTS)
    large_em.update(mdpsettings.get("large_EM", {}))
    large_em.update(
        {"ref_t": mdpsettings.get("large_EM", {}).get("ref_t", temperature)}
    )
    large_em_file = mdpfilewriter.create_energyminisation_mdp_file(
        "large_EM.mdp", cationpi=cationpi, **large_em
    )
    large_eq = copy.deepcopy(gromacsdefaults.DROPLET_LARGE_EQ_DEFAULTS)
    large_eq.update(mdpsettings.get("large_EQ", {}))
    large_eq.update(
        {"ref_t": mdpsettings.get("large_EQ", {}).get("ref_t", temperature)}
    )
    large_eq_file = mdpfilewriter.create_mdproduction_mdp_file(
        "large_EQ.mdp", cationpi=cationpi, **large_eq
    )
    return {
        "small_EM": small_em_file,
        "small_EQ": small_eq_file,
        "small_EQ_NPT": small_eq_npt_file,
        "large_EM": large_em_file,
        "large_EQ": large_eq_file,
    }


def create_video_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for droplet simulations.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for droplet simulations.

    """
    temperature = 300 if temperature is None else temperature
    video_prod = copy.deepcopy(gromacsdefaults.VIDEO_DEFAULTS)
    video_prod.update(mdpsettings.get("video_prod", {}))
    video_prod.update(
        {"ref_t": mdpsettings.get("video_prod", {}).get("ref_t", temperature)}
    )
    video_prod_file = mdpfilewriter.create_mdproduction_mdp_file(
        "video_prod.mdp", cationpi=cationpi, **video_prod
    )

    return {"video_prod": video_prod_file}

def create_lifetime_mdp_files(mdpsettings, cationpi=False, temperature=None):
    """Create MDP files from input settings for lifetime simulations.

    Parameters
    ----------
    mdpsettings : dict
        Dictionary of settings for each MDP type.

    Returns
    -------
    dict
        MDP type:filename for droplet simulations.

    """
    temperature = 300 if temperature is None else temperature
    lifetime_prod = copy.deepcopy(gromacsdefaults.LIFETIME_DEFAULTS)
    lifetime_prod.update(mdpsettings.get("lifetime_prod", {}))
    lifetime_prod.update(
        {"ref_t": mdpsettings.get("lifetime_prod", {}).get("ref_t", temperature)}
    )
    lifetime_prod_file = mdpfilewriter.create_mdproduction_mdp_file(
        "lifetime_prod.mdp", cationpi=cationpi, **lifetime_prod
    )

    return {"lifetime_prod": lifetime_prod_file}
