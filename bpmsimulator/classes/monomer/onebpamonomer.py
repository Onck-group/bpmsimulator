# -*- coding: utf-8 -*-
"""
1BPA monomer class.

:Authors:
    Mark Driver <mdd31>
"""

import logging
from bpmsimulator.classes.bead.particle import Particle
from bpmsimulator.classes.abstract.monomer import Monomer
from bpmsimulator.utils.pdbutils import hybrid36_serial
import bpmsimulator.classes.abstract.gromacsapi as gromacsapi
import bpmsimulator.information.onebpadata as onebpadata
import bpmsimulator.information.aainformation as residueinf

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


class OnebpaMonomer(Monomer, gromacsapi.GromacsPotentialApi):
    """"""

    def __init__(
        self,
        residue_name,
        position,
        monomer_id,
        residue_number,
        chain_id=None,
        folded=False,
        bead_prefix="",
        prefix_residues=None,
    ):
        """
        Parameters
        ----------
        bead_prefix : str
            Optional single-letter prefix (e.g. "B" or "N") that gets prepended
            to the atom_name for residues listed in prefix_residues. This is
            used to give a specific molecule (e.g. FBL) its own distinct bead
            types in GROMACS so we can set asymmetric per-protein interaction
            parameters without affecting the standard bead types.
        prefix_residues : list of str
            One-letter residue codes that should receive the prefix. Pass
            ["A","R","N","D","C","Q","E","G","H","I","L","K","M","F","P","S",
             "T","W","Y","V"] to prefix every residue. If empty list and
            bead_prefix is set, no residues are prefixed.
        """
        self._residue = residue_name
        self._folded = folded
        self._bead_prefix = bead_prefix
        self._prefix_residues = prefix_residues if prefix_residues is not None else []
        self._beads = self._make_beads(residue_name, position, monomer_id)
        self._monomer_id = monomer_id
        self._residue_id = residue_number
        self._chain_id = self._set_chain_id(chain_id)
        self._internal_bonds = None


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
        
    def __repr__(self):
        """"""
        return f"""OnebpaMonomer({self.residue}, {self.core_position}, {self.monomer_id}, {self.chain_position}, folded={self.is_folded})
"""

    def __eq__(self, other):
        """"""
        if not isinstance(other, OnebpaMonomer):
            return False

        return (
            self.residue == other.residue
            and self.monomer_id == other.monomer_id
            and self.chain_position == other.chain_position
            and self.chain_id == other.chain_id
            and self.beads == other.beads
        )

    @property
    def monomer_id(self):
        """"""
        return self._monomer_id

    @property
    def monomer_type(self):
        return "1bpa"

    @property
    def internal_bonds(self):
        """"""
        return self._internal_bonds

    @property
    def residue(self):
        """"""
        return self._residue

    @property
    def chain_id(self):
        """"""
        return self._chain_id

    @property
    def is_folded(self):
        """"""
        return self._folded

    @property
    def chain_position(self):
        """"""
        return self._residue_id

    @property
    def beads(self):
        return self._beads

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

    @property
    def _original_atom_name(self):
        """Standard 1BPA atom name without any molecule-specific prefix.
        Used internally for charge / hydrophobicity dictionary fallback
        lookups when a prefixed bead name is not in the default dicts."""
        base = residueinf.AA_LIB[self.residue]
        if self.is_folded:
            return f"F{base}"
        return base
        
    @property
    def atom_name(self):
        """GROMACS atom (bead) type name.

        Without prefix:           R    or  FR    (standard 1BPA naming)
        With prefix "B" unfolded: BR   (B for FBL beads, for example)
        With prefix "B" folded:   BFR  (prefix is BEFORE the F)

        The prefix is only applied when bead_prefix is set AND the residue
        one-letter code appears in prefix_residues.
        """
        base = residueinf.AA_LIB[self.residue]
        if self.is_folded:
            base = f"F{base}"
        if self._bead_prefix and (residueinf.AA_LIB[self.residue] in self._prefix_residues):
            return f"{self._bead_prefix}{base}"
        return base

    def translate(self, translation_vector):
        """"""
        translated_beads = [bead.translate(translation_vector) for bead in self.beads]
        new_monomer = OnebpaMonomer(
            self.residue,
            translated_beads[0].position,
            self.monomer_id,
            self.chain_position,
            chain_id=self.chain_id,
            folded=self.is_folded,
            bead_prefix=self._bead_prefix,
            prefix_residues=self._prefix_residues,
        )
        return new_monomer

    def translate_self(self, translation_vector):
        """"""
        translated_beads = [
            bead.translate_self(translation_vector) for bead in self.beads
        ]

    def rotate(self, rotation_matrix):
        """"""
        rotated_beads = [bead.rotate(rotation_matrix) for bead in self.beads]
        new_monomer = OnebpaMonomer(
            self.residue,
            rotated_beads[0].position,
            self.monomer_id,
            self.chain_position,
            chain_id=self.chain_id,
            folded=self.is_folded,
            bead_prefix=self._bead_prefix,
            prefix_residues=self._prefix_residues,
        )
        return new_monomer

    def rotate_self(self, rotation_matrix):
        """"""
        rotated_beads = [bead.rotate_self(rotation_matrix) for bead in self.beads]

    def create_copy(self, monomer_id, chain_id):
        """"""
        return OnebpaMonomer(
            self.residue,
            self.core_position,
            monomer_id,
            self.chain_position,
            chain_id=chain_id,
            folded=self.is_folded,
            bead_prefix=self._bead_prefix,
            prefix_residues=self._prefix_residues,
        )

    def to_pdb(self):
        """Output PDB atom information for monomer unit positions.

        Based on https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html

        Returns
        -------
        TYPE
            DESCRIPTION.

        """

        information_list = [
            "ATOM",
            self.monomer_id + 1,
            self.atom_name,
            "",
            self.residue,
            self.chain_id, #chainID
            self.chain_position,
            "",
            self.core_position[0],
            self.core_position[1],
            self.core_position[2],
            1.00,
            0.00,
        ]
        information_list = list(information_list)
        information_list[1] = hybrid36_serial(int(information_list[1]), 5)

        return "{:6s}{:>5s} {:^4s}{:1s}{:3s} {:1s}{:4d}{:1s}   {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}".format(
            *information_list
        )

    def to_itp(self):
        """"""
        return "{:d} \t {:s} \t {:d} \t {:s} \t {:s} \t {:d}".format(
            self.chain_position,
            self.atom_name,
            self.chain_position,
            self.residue,
            self.atom_name,
            self.chain_position,
        )

    def serialize(self):
        """"""
        return {
            "beads": {bead.id: bead.serialize() for bead in self.beads},
            "monomer ID": self.monomer_id,
            "residue": self.residue,
            "chain_position": self.chain_position,
            "internal_bonds": self.internal_bonds,
        }

    def _make_beads(self, residue_name, position, monomer_id):
        """"""
        atom_name = self.atom_name
        # If a molecule-specific prefix has been applied (e.g. BR for FBL Arg),
        # the prefixed name may not be in the default DEFAULT_CHARGE / DEFAULT_HP
        # dicts. Fall back to the standard 1BPA name for those lookups so the
        # internal Particle still gets a sensible charge and hp value.
        # NOTE: GROMACS will use the prefixed atom_name to read interaction
        # parameters from the [ atomtypes ] / [ nonbond_params ] sections of
        # the topology, which are populated separately (see onebpadata).
        lookup_name = self._original_atom_name
        element = f"{residueinf.AA_LIB[residue_name]}1"
        onebpa_particle = Particle(
            residue_name,
            monomer_id,
            position=position,
            mass=onebpadata.mass,
            charge=onebpadata.DEFAULT_CHARGE.get(
                atom_name, onebpadata.DEFAULT_CHARGE.get(lookup_name, 0)
            ),
            element=element,
            hydrophobicity=onebpadata.DEFAULT_HP_DICT_V2_2.get(
                atom_name, onebpadata.DEFAULT_HP_DICT_V2_2.get(lookup_name, 0.5)
            ),
        )
        return [onebpa_particle]
