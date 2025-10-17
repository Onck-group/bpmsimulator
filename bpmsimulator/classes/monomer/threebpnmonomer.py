# -*- coding: utf-8 -*-
"""
3SPN monomer class.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.abstract.monomer import Monomer
from bpmsimulator.utils.pdbutils import hybrid36_serial
import bpmsimulator.classes.abstract.gromacsapi as gromacsapi
import bpmsimulator.information.threebpndata as threebpndata
import bpmsimulator.utils.geometryutils as geometryutils



logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARNING)


class ThreebpnMonomer(Monomer, gromacsapi.GromacsPotentialApi):
    """Monomer for a 3SPN unit"""

    @classmethod
    def from_position_array(
        cls, na_type, position_array, monomer_id, chain_id=None, bead_start_index=0
    ):
        """Create ThreespnMonomer from position array.

        Parameters
        ----------
        cls : TYPE
            DESCRIPTION.
        na_type : str
            Nucleic acid residue type.
        position_array : array-like
            Positon array for all 3 beads.
        monomer_id : int
            Monomer ID number.
        chain_id : int, optional
            Chain ID. The default is None.
        bead_start_index : int, optional
            Bead index start. The default is 0.

        Returns
        -------
        ThreespnMonomer
            New ThreespnMonomer.

        """
        base_type = threebpndata.RESNAME_NUCLEOTIDE_MAP[na_type]
        LOGGER.info("base type: %s", base_type)
        if len(position_array) == 3:
            phosphate_bead = Particle(
                "NP",
                bead_id=bead_start_index,
                position=position_array[0],
                mass=threebpndata.BEAD_MASSES["NP"],
                charge=threebpndata.BEAD_CHARGES["NP"],
                diameter=threebpndata.BEAD_DIAMETERS["NP"],
                element="NP1",
                hydrophobicity=threebpndata.BEAD_EPSILON,
            )
            sugar_bead = Particle(
                "NR",
                bead_id=bead_start_index + 1,
                position=position_array[1],
                mass=threebpndata.BEAD_MASSES["NR"],
                charge=threebpndata.BEAD_CHARGES["NR"],
                diameter=threebpndata.BEAD_DIAMETERS["NR"],
                element="NR1",
                hydrophobicity=threebpndata.BEAD_EPSILON,
            )
            base_bead = Particle(
                base_type,
                bead_id=bead_start_index + 2,
                position=position_array[2],
                mass=threebpndata.BEAD_MASSES[base_type],
                charge=threebpndata.BEAD_CHARGES[base_type],
                diameter=threebpndata.BEAD_DIAMETERS[base_type],
                element=f"{base_type}1",
                hydrophobicity=threebpndata.BEAD_EPSILON,
            )
        else:
            phosphate_bead = None
            sugar_bead = Particle(
                "NR",
                bead_id=bead_start_index,
                position=position_array[0],
                mass=threebpndata.BEAD_MASSES["NR"],
                charge=threebpndata.BEAD_CHARGES["NR"],
                diameter=threebpndata.BEAD_DIAMETERS["NR"],
                element="NR1",
                hydrophobicity=threebpndata.BEAD_EPSILON,
            )
            base_bead = Particle(
                base_type,
                bead_id=bead_start_index + 1,
                position=position_array[1],
                mass=threebpndata.BEAD_MASSES[base_type],
                charge=threebpndata.BEAD_CHARGES[base_type],
                diameter=threebpndata.BEAD_DIAMETERS[base_type],
                element=f"{base_type}1",
                hydrophobicity=threebpndata.BEAD_EPSILON,
            )
        return ThreebpnMonomer(
            na_type,
            phosphate_bead,
            sugar_bead,
            base_bead,
            monomer_id=monomer_id,
            chain_id=chain_id,
        )

    def __init__(
        self, na_type, phosphate_bead, sugar_bead, base_bead, monomer_id, chain_id=None
    ):
        """

        Returns
        -------
        None.

        """
        self._residue_type = na_type
        self._phosphate_bead = phosphate_bead
        self._sugar_bead = sugar_bead
        self._base_bead = base_bead
        self._monomer_id = monomer_id
        self._chain_id = self._set_chain_id(chain_id)

    def _set_chain_id(self, chain_id):
        """
        

        Parameters
        ----------
        chain_id : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
        if chain_id is None:
            return "A"
        elif (chain_id.isalpha() and len(chain_id) ==1):
            return chain_id
        else:
            raise ValueError("Value is not a single alphabetical character.")

    def __eq__(self, other):
        """"""
        if not isinstance(other, ThreebpnMonomer):
            return False
        LOGGER.info("BEADS equal: %s", self.phosphate_bead == other.phosphate_bead)
        LOGGER.debug(
            "bead components: id: %s, name: %s",
            self.phosphate_bead.name == other.phosphate_bead.name,
            self.phosphate_bead.id == other.phosphate_bead.id,
        )
        LOGGER.debug(
            "bead components: element: %s, mass: %s",
            self.phosphate_bead.element == other.phosphate_bead.element,
            self.phosphate_bead.mass == other.phosphate_bead.mass,
        )
        LOGGER.info(
            "Bead element: %s, %s",
            self.phosphate_bead.element,
            other.phosphate_bead.element,
        )
        LOGGER.info("BEADS equal: %s", self.sugar_bead == other.sugar_bead)
        LOGGER.info("BEADS equal: %s", self.base_bead == other.base_bead)
        return (
            self.residue == other.residue
            and self.phosphate_bead == other.phosphate_bead
            and self.sugar_bead == other.sugar_bead
            and self.base_bead == other.base_bead
            and self.monomer_id == other.monomer_id
            and self.chain_id == other.chain_id
        )

    @property
    def monomer_id(self):
        """"""
        return self._monomer_id

    @property
    def phosphate_bead(self):
        """"""
        return self._phosphate_bead

    @property
    def sugar_bead(self):
        """"""
        return self._sugar_bead

    @property
    def base_bead(self):
        """"""
        return self._base_bead

    @property
    def monomer_type(self):
        return "3spn"

    @property
    def internal_bonds(self):
        """"""

    @property
    def residue(self):
        """"""
        return self._residue_type

    @property
    def chain_id(self):
        """"""
        return self._chain_id

    @property
    def chain_position(self):
        """"""
        return self.monomer_id

    @property
    def beads(self):
        """"""
        if self.phosphate_bead is not None:
            return [self.phosphate_bead, self.sugar_bead, self.base_bead]
        else:
            return [self.sugar_bead, self.base_bead]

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
        return geometryutils.calculate_geometric_centroid_vector(self.ordered_positions)

    @property
    def centre_of_mass(self):
        """"""
        return geometryutils.calculate_mass_centroid_vector(
            self.ordered_positions, self.ordered_masses
        )

    @property
    def geometric_centroid(self):
        """"""
        return geometryutils.calculate_geometric_centroid_vector(self.ordered_positions)

    def translate(self, translation_vector):
        """"""
        translated_beads = [
            bead.translate(translation_vector) for bead in self.ordered_beads
        ]
        return ThreebpnMonomer(
            self.residue,
            translated_beads[0],
            translated_beads[1],
            translated_beads[2],
            monomer_id=self.monomer_id,
            chain_id=self.chain_id,
        )

    def translate_self(self, translation_vector):
        """"""
        translated_beads = [
            bead.translate_self(translation_vector) for bead in self.beads
        ]

    def rotate(self, rotation_matrix):
        """"""
        rotated_beads = [bead.rotate(rotation_matrix) for bead in self.ordered_beads]
        LOGGER.info("rotated_beads: %s", [bead.serialize() for bead in rotated_beads])
        return ThreebpnMonomer(
            self.residue,
            rotated_beads[0],
            rotated_beads[1],
            rotated_beads[2],
            monomer_id=self.monomer_id,
            chain_id=self.chain_id,
        )

    def rotate_self(self, rotation_matrix):
        """"""
        rotated_beads = [bead.rotate_self(rotation_matrix) for bead in self.beads]

    def create_copy(self, monomer_id, chain_id, bead_index_start):
        """"""
        return self.from_position_array(
            self.residue,
            self.ordered_positions,
            monomer_id=monomer_id,
            chain_id=chain_id,
            bead_start_index=bead_index_start,
        )

    def to_pdb(self):
        """Output PDB atom information for monomer unit positions.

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
                self.residue,
                self.chain_id,
                self.chain_position + 1,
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
                self.monomer_id + 1,
                self.residue,
                bead.name,
                bead.id + 1,
            )
            bead_itp_lines.append(itp_line)
        return "\n".join(bead_itp_lines)

    def serialize(self):
        """"""
        return {
            "beads": {bead.id: bead.serialize() for bead in self.beads},
            "monomer ID": self.monomer_id,
            "residue": self.residue,
            "chain_position": self.chain_position,
            "internal_bonds": self.internal_bonds,
        }
