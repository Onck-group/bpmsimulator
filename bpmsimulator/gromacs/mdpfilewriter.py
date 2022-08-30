# -*- coding: utf-8 -*-
"""
MDP file writer. Allows creation of MDP files.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import copy
import bpmsimulator.information.gromacsdefaults as gromacsdefaults


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def create_energyminisation_mdp_file(filename, **kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    contents = create_energyminisation_mdp_contents(**kwargs)
    with open(filename, "w") as outfile:
        outfile.write(contents)
    return filename


def create_equilibration_mdp_file(filename, **kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    contents = create_equilibration_mdp_contents(**kwargs)
    with open(filename, "w") as outfile:
        outfile.write(contents)
    return filename


def create_mdproduction_mdp_file(filename, **kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    contents = create_mdproduction_mdp_contents(**kwargs)
    with open(filename, "w") as outfile:
        outfile.write(contents)
    return filename


def create_energyminisation_mdp_contents(cationpi=False, **kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    inputargs = {}
    if cationpi:
        inputargs.update(copy.deepcopy(gromacsdefaults.CATION_PI_DEFAULT_ENERGY_GROUPS))
    inputargs.update(**kwargs)
    return generate_mdp_contents(**inputargs)


def create_equilibration_mdp_contents(cationpi=False, **kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    inputargs = {}
    if cationpi:
        inputargs.update(copy.deepcopy(gromacsdefaults.CATION_PI_DEFAULT_ENERGY_GROUPS))
    inputargs.update(**kwargs)
    return generate_mdp_contents(**inputargs)


def create_mdproduction_mdp_contents(cationpi=False, **kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    inputargs = {}
    if cationpi:
        inputargs.update(copy.deepcopy(gromacsdefaults.CATION_PI_DEFAULT_ENERGY_GROUPS))
    inputargs.update(**kwargs)
    return generate_mdp_contents(**inputargs)


def generate_mdp_contents(**kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    contents = generate_simulation_control_section(**kwargs)
    contents += generate_forces_section(**kwargs)
    contents += generate_integrator_section(**kwargs)
    return contents


def generate_simulation_control_section(**kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    integrator = kwargs.get("integrator")
    emsettings = ""
    if integrator == "steep":
        emsettings = """emtol               = {}
emstep              = {}""".format(
            kwargs.get("emtol"), kwargs.get("emstep")
        )
    timestep = kwargs.get("timestep")
    nsteps = kwargs.get("nsteps")
    commmode = kwargs.get("commmode")
    nstcomm = kwargs.get("nstcomm")
    nstxout = kwargs.get("nstxout")
    nstvout = kwargs.get("nstvout")
    nstfout = kwargs.get("nstfout")

    control_section = """; RUN CONTROL PARAMETERS
integrator          = {integrator}
{emsettings}
dt                  = {timestep} ; ps !
nsteps              = {nsteps} ; total 0.1 ns.
comm_mode = {commmode}
nstcomm             = {nstcomm}

; OUTPUT CONTROL OPTIONS
; Output frequency for coords (x), velocities (v) and forces (f)
nstxout             = {nstxout}     ; collect data every 1 ps
nstvout             = {nstvout}
nstfout             = {nstfout}
""".format(
        integrator=integrator,
        emsettings=emsettings,
        timestep=timestep,
        nsteps=nsteps,
        commmode=commmode,
        nstcomm=nstcomm,
        nstxout=nstxout,
        nstvout=nstvout,
        nstfout=nstfout,
    )

    return control_section


def generate_forces_section(**kwargs):
    """"""
    LOGGER.debug(f"Forces kwargs: {kwargs}")
    cutoffscheme = kwargs.get("cutoffscheme")
    nstlist = kwargs.get("nstlist")
    ns_type = kwargs.get("ns_type")
    pbc = kwargs.get("pbc")
    rlist = kwargs.get("rlist")
    coulombtype = kwargs.get("coulombtype")
    rcoulomb = kwargs.get("rcoulomb")
    epsilon_r = kwargs.get("epsilon_r")
    vdw_type = kwargs.get("vdw_type")
    rvdw = kwargs.get("rvdw")
    table_extension = kwargs.get("table_extension")
    forces_section = f"""
; NEIGHBORSEARCHING PARAMETERS
cutoff-scheme = {cutoffscheme}
; nblist update frequency
nstlist             = {nstlist}
; ns algorithm (simple or grid)
ns_type             = {ns_type}
; Periodic boundary conditions: xyz (default), no (vacuum)
; or full (infinite systems only)
pbc                 = {pbc}
; nblist cut-off
rlist               = {rlist}

; OPTIONS FOR ELECTROSTATICS AND VDW
; Method for doing electrostatics
coulombtype         = {coulombtype}
rcoulomb            = {rcoulomb}
; Relative dielectric constant for the medium and the reaction field
epsilon_r           = {epsilon_r}
; Method for doing Van der Waals
vdw-type            = {vdw_type}
; cut-off lengths
rvdw                = {rvdw}
; table-extension
table-extension     = {table_extension}
"""

    if "energygrps" in kwargs.keys():
        energygrps = kwargs.get("energygrps")
        energygrp_table = kwargs.get("energy_group_table")
        energy_group_setup = f"""

energygrps = {energygrps}
energygrp_table = {energygrp_table}
"""
        forces_section += energy_group_setup
    return forces_section


def generate_integrator_section(**kwargs):
    """"""
    LOGGER.debug(f"kwargs: {kwargs}")
    ld_seed = kwargs.get("ld_seed")
    tcouple = kwargs.get("Tcouple")
    tc_grps = kwargs.get("tc_grps")
    tau_t = kwargs.get("tau_t")
    ref_t = kwargs.get("ref_t")
    gen_vel = kwargs.get("gen_vel")
    gen_temp = kwargs.get("gen_temp")
    gen_seed = kwargs.get("gen_seed")
    section = """
; LANGEVIN DYNAMICS OPTIONS
; Friction coefficient (amu/ps) and random seed, If zero =amu/tau_t
ld-seed                  = {}

; OPTIONS FOR WEAK COUPLING ALGORITHMS
; Temperature coupling
Tcoupl                = {}
; Groups to couple separately

tc-grps               = {}
tau_t                 = {}
ref_t                 = {}


; GENERATE VELOCITIES FOR STARTUP RUN
gen_vel             = {}
gen_temp            = {}
gen_seed            = {}
""".format(
        ld_seed, tcouple, tc_grps, tau_t, ref_t, gen_vel, gen_temp, gen_seed
    )

    if kwargs.get("pressure", False):
        pcouple = kwargs.get("pcoupl", gromacsdefaults.PRESSURE_SLAB_DEFAULTS["pcoupl"])
        pcoupltype = kwargs.get(
            "pcoupltype", gromacsdefaults.PRESSURE_SLAB_DEFAULTS["pcoupltype"]
        )
        tau_p = kwargs.get("tau-p", gromacsdefaults.PRESSURE_SLAB_DEFAULTS["tau-p"])
        ref_p = kwargs.get("ref-p", gromacsdefaults.PRESSURE_SLAB_DEFAULTS["ref-p"])
        compressibility = kwargs.get(
            "compressibility", gromacsdefaults.PRESSURE_SLAB_DEFAULTS["compressibility"]
        )
        pressure_coupling = f"""
pcoupl      = {pcouple}
pcoupltype  = {pcoupltype}
tau-p        =      {tau_p}
ref-p        =     {ref_p}
compressibility=   {compressibility}
"""
        section += pressure_coupling
    return section
