# -*- coding: utf-8 -*-
"""
1BPS monosacch class (monosaccharide).

:Authors:
    Mark Driver <mdd31>
    Saber Shakibi <sbr-shakibi>
"""

import logging
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.bead.virtualsite import VirtualSite
from bpmsimulator.classes.abstract.monomer import Monomer
import bpmsimulator.classes.abstract.gromacsapi as gromacsapi
from bpmsimulator.information import onebps_data
from bpmsimulator.utils.pdbutils import hybrid36_serial


logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpsMonomer(Monomer, gromacsapi.GromacsPotentialApi):
    """"""

    @classmethod
    def from_position_array(
        cls, monosacch_type, position_array, monosacch_id, chain_id="A", bead_start_index=0
    ):
        """Create Monosaccharide from position array.

        Parameters
        ----------
        cls : TYPE
            DESCRIPTION.
        monosacch_type : str
            Monosaccharide type.
        position_array : array-like
            Positon array for all beads in this monosaccharide.
        monosacch_id : int
            monosacch ID number.
        chain_id : int, optional
            Chain ID. The default is None.
        bead_start_index : int, optional
            Bead index start. The default is 0.

        Returns
        -------
        Onebpsmonosacch
            New Onebpsmonosacch.

        """
        
        LOGGER.info("Monosaccharide type: %s", monosacch_type)
        V_site = None
        if len(monosacch_type)==3:
            monosacch_type = onebps_data.Name_dic_3to1[monosacch_type][1]
        
        if monosacch_type == 'G':

            if len(position_array)==2:
                V_site = VirtualSite("SVG",
                    bead_start_index+1,
                    [bead_start_index,bead_start_index+2],
                    position=position_array[1],
                    charge=onebps_data.DEFAULT_CHARGE['SVG'],
                    diameter=onebps_data.sigma_Ghavami,
                    element="SVG",
                    hydrophobicity=onebps_data.epsilon_Ghavami
                )
            Bead = Particle('SG',
                bead_id=bead_start_index,
                position=position_array[0],
                mass=onebps_data.DEFAULT_MASS['SG'],
                charge=onebps_data.DEFAULT_CHARGE['SG'],
                diameter=0,     # GCU beads do not have a non-bonded interactions
                element="SG",
                hydrophobicity=0,
            )

            
        elif monosacch_type == 'N':
            if len(position_array)==2:
                V_site= VirtualSite("SVN",
                    bead_start_index+1,
                    [bead_start_index,bead_start_index+2],
                    position=position_array[1],
                    charge=onebps_data.DEFAULT_CHARGE['SVG'],
                    diameter=onebps_data.sigma_Ghavami,
                    element="SVG",
                    hydrophobicity=onebps_data.epsilon_Ghavami
                )
            Bead = Particle('SN',
                bead_start_index,
                position=position_array[0],
                mass=onebps_data.DEFAULT_MASS['SN'],
                charge=onebps_data.DEFAULT_CHARGE['SN'],
                diameter=0,     # GCU beads do not have a non-bonded interactions
                element="SN",
                hydrophobicity=0,
            )
        elif monosacch_type == 'A':
            if len(position_array)==2:
                V_site= VirtualSite("SVA",
                    bead_start_index+1,
                    [bead_start_index,bead_start_index+2],
                    position=position_array[1],
                    charge=onebps_data.DEFAULT_CHARGE['SVA'],
                    diameter=onebps_data.sigma_Ghavami,
                    element="SVA",
                    hydrophobicity=onebps_data.epsilon_Ghavami
                )
            Bead  = Particle('SA',
                bead_start_index ,
                position=position_array[0],
                mass=onebps_data.DEFAULT_MASS['SA'],
                charge=onebps_data.DEFAULT_CHARGE['SA'],
                diameter=0,     # This bead does not have a non-bonded interactions
                element="SA",
                hydrophobicity=0,
            )
        elif monosacch_type == 'S':
            if len(position_array)==2:
                V_site= VirtualSite("SVS",
                    bead_start_index+1,
                    [bead_start_index,bead_start_index+2],
                    position=position_array[1],
                    charge=onebps_data.DEFAULT_CHARGE['SVS'],
                    diameter=onebps_data.sigma_Ghavami,
                    element="SVS",
                    hydrophobicity=onebps_data.epsilon_Ghavami
                )
            Bead  = Particle('SS',
                bead_start_index ,
                position=position_array[0],
                mass=onebps_data.DEFAULT_MASS['SS'],
                charge=onebps_data.DEFAULT_CHARGE['SS'],
                diameter=0,     # This bead does not have a non-bonded interactions
                element="SS",
                hydrophobicity=0,
            )
        elif monosacch_type == 'X':
            if len(position_array)==2:
                V_site= VirtualSite("SVSU",
                    bead_start_index+1,
                    [bead_start_index,bead_start_index+2],
                    position=position_array[1],
                    charge=onebps_data.DEFAULT_CHARGE['SVSU'],
                    diameter=onebps_data.sigma_Ghavami,
                    element="SVSU",
                    hydrophobicity=onebps_data.epsilon_Ghavami
                )
            Bead  = Particle('SSU',
                bead_start_index,
                position=position_array[0],
                mass=onebps_data.DEFAULT_MASS['SSU'],
                charge=onebps_data.DEFAULT_CHARGE['SSU'],
                diameter=0,     # This bead does not have a non-bonded interactions
                element="SSU",
                hydrophobicity=0,
            )
        elif monosacch_type == 'Y':
            if len(position_array)==2:
                V_site= VirtualSite("SVAU",
                    bead_start_index+1,
                    [bead_start_index,bead_start_index+2],
                    position=position_array[1],
                    charge=onebps_data.DEFAULT_CHARGE['SVAU'],
                    diameter=onebps_data.sigma_Ghavami,
                    element="SVAU",
                    hydrophobicity=onebps_data.epsilon_Ghavami
                )
            Bead  = Particle('SAU',
                bead_start_index,
                position=position_array[0],
                mass=onebps_data.DEFAULT_MASS['SAU'],
                charge=onebps_data.DEFAULT_CHARGE['SAU'],
                diameter=0,     # This bead does not have a non-bonded interactions
                element="SAU",
                hydrophobicity=0,
            )
        elif monosacch_type == 'Z':
            if len(position_array)==2:
                V_site= VirtualSite("SVGU",
                    bead_start_index+1,
                    [bead_start_index,bead_start_index+2],
                    position=position_array[1],
                    charge=onebps_data.DEFAULT_CHARGE['SVGU'],
                    diameter=onebps_data.sigma_Ghavami,
                    element="SVGU",
                    hydrophobicity=onebps_data.epsilon_Ghavami
                )

            Bead  = Particle('SGU',
                bead_start_index,
                position=position_array[0],
                mass=onebps_data.DEFAULT_MASS['SGU'],
                charge=onebps_data.DEFAULT_CHARGE['SGU'],
                diameter=0,     # This bead does not have a non-bonded interactions
                element="SGU",
                hydrophobicity=0,
            )
        
        return OnebpsMonomer(
            onebps_data.Name_dic_1to3["S"+monosacch_type],
            Bead,
            V_site,
            monosacch_id=monosacch_id,
            chain_id=chain_id,
        ) # The one letter code is changed into a three letter code here.


    def __init__(
        self, monosacch_type, bead_site, v_site, monosacch_id, chain_id=None):
        """"""
        self._name = monosacch_type
        self._bead_site = bead_site
        self._v_site = v_site
        self._monosacch_id = monosacch_id
        if chain_id is not None:
            self._chain_id = chain_id
        else:
            self._chain_id = "A"
        self._internal_bonds = None
        

    def __repr__(self):
        """"""
        return f"""OnebpsMonomer({self.name}, {self.beads}, {self.monosacch_id}, {self.chain_id})
"""

    def __eq__(self, other):
        """"""
        if not isinstance(other, OnebpsMonomer):
            return False

        if not (
            self.name == other.name
            and self.monosacch_id == other.monosacch_id
            and self.chain_id == other.chain_id
            ):
            return False
        
        return (
            self._bead_site == other._bead_site
            and self._v_site == other._v_site
        )
    
        

    @property
    def monosacch_id(self):
        """"""
        return self._monosacch_id

    @property
    def monosacch_type(self):
        return self._name

    @property
    def chain_position(self):
        """"""
        return self.monomer_id

    @property
    def monomer_id(self):
        """"""
        return self._monosacch_id


    @property
    def internal_bonds(self):
        """"""
        return self._internal_bonds

    @property
    def name(self):
        """"""
        return self._name

    @property
    def monomer_type(self):
        """"""
        return "1BPS"

    @property
    def chain_id(self):
        """"""
        return self._chain_id

    @property
    def beads(self):
        if self._v_site is not None:
            return [self._bead_site, self._v_site,]
        else:
            return [self._bead_site]

    @property
    def ordered_beads(self):
        """"""
        return self.beads

    @property
    def masses(self):
        return {bead.id: bead.mass for bead in self.beads}

    @property
    def ordered_masses(self):
        return [self.masses[bead_id] for bead_id in sorted(self.masses.keys())]

    @property
    def positions(self):
        """"""
        return {bead.id: bead.position for bead in self.beads}

    @property
    def ordered_positions(self):
        """"""
        return [self.positions[bead_id] for bead_id in sorted(self.positions.keys())]

    @property
    def ordered_positions_as_quantities(
        self,
    ):
        """"""
        return [bead.position_as_quantity for bead in self.ordered_beads]

    @property
    def core_position(self):
        """"""

        return self.beads[0].position

    @property
    def centre_of_mass(self):
        """"""
        return self.beads[0].position

    @property
    def geometric_centroid(self):
        """"""
        return self.beads[0].position


    def translate(self, translation_vector):
        """"""
        translated_beads = [bead.translate(translation_vector) for bead in self.beads]
        if len(translated_beads) >  1:
            new_monosacch = OnebpsMonomer(
                self.name,
                *translated_beads,
                self.monosacch_id,
                chain_id=self.chain_id
                )
        else:
            new_monosacch = OnebpsMonomer(
                self.name,
                *translated_beads,
                None,
                self.monosacch_id,
                chain_id=self.chain_id
                )
        return new_monosacch

    def translate_self(self, translation_vector):
        """"""
        translated_beads = [
            bead.translate_self(translation_vector) for bead in self.beads
        ]

    def rotate(self, rotation_matrix):
        """"""
        rotated_beads = [bead.rotate(rotation_matrix) for bead in self.beads]
        if len(rotated_beads) >1:
            new_monosacch = OnebpsMonomer(
                self.name,
                *rotated_beads,
                self.monosacch_id,
                chain_id=self.chain_id,
        )
        else:
            new_monosacch = OnebpsMonomer(
                self.name,
                *rotated_beads,
                None,
                self.monosacch_id,
                chain_id=self.chain_id,
        )
        return new_monosacch

    def rotate_self(self, rotation_matrix):
        """"""
        rotated_beads = [bead.rotate_self(rotation_matrix) for bead in self.beads]

    def create_copy(self, monosacch_id, chain_id,bead_start_index):
        """"""
        bead_site = self._bead_site.create_copy(bead_start_index)
        v_site = self._v_site.create_copy(bead_start_index+1,) if self._v_site is not None else None
        return OnebpsMonomer(
            self.name,
            bead_site,
            v_site,
            monosacch_id,
            chain_id=chain_id,
        )

    def to_pdb(self):
        """Output PDB atom information for monosacch unit positions.

        Based on https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html

        Returns
        -------
        TYPE
            DESCRIPTION.

        """
        
        bead_pdb_lines = []
        LOGGER.debug(f"ordered beads: {self.ordered_beads}")
        for bead in self.ordered_beads:
            LOGGER.debug(f"bead: {bead.serialize()}")
            information_list = [
                "ATOM",
                bead.id + 1,
                bead.name,
                "",
                self.monosacch_type,
                self.chain_id,
                self.monosacch_id + 1,
                "",
                bead.position[0],
                bead.position[1],
                bead.position[2],
                1.00,
                0.00,
            ]
            information_list = list(information_list)
            information_list[1] = hybrid36_serial(int(information_list[1]), 5)
            line = "{:6s}{:>5s} {:^4s}{:1s}{:3s} {:1s}{:4d}{:1s}   {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}".format(
                *information_list
            )
            bead_pdb_lines.append(line)
        return "\n".join(bead_pdb_lines)

    def to_itp(self):
        """"""
        bead_itp_lines = []
        for bead in self.ordered_beads:
            itp_line = "{:d} \t {:s} \t {:d} \t {:s} \t {:s} \t {:d}".format(
                bead.id + 1,
                bead.name,
                self.monosacch_id + 1,
                self.monosacch_type,
                bead.name,
                bead.id + 1,
            )
            bead_itp_lines.append(itp_line)
        return "\n".join(bead_itp_lines)

    def vsite_to_itp(self):
        ""
        vsite_index = self._v_site.id +1
        defining_particle1 = self._v_site.defining_particles[0] +1
        defining_particle2 = self._v_site.defining_particles[1] +1
        return f"{vsite_index:d} \t {defining_particle1:d} \t {defining_particle2:d} \t 1 \t 0.5" # mid point between two defining particles

    def serialize(self):
        """"""
        return {
            "beads": {bead.id: bead.serialize() for bead in self.beads},
            "monomer ID": self.monosacch_id,
            "name": self.name,
            "internal_bonds": self.internal_bonds,
        }

