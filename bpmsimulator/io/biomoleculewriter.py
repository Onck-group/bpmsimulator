# -*- coding: utf-8 -*-
"""
Biomolecule file writers.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import textwrap

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)


def write_pdb_file(molecule_list, filename, title="CHAIN", model=1):
    """"""

    pdb_contents = """TITLE     {:s}
MODEL        {:d}
""".format(
        title,
        model,
    )
    for molecule in molecule_list:
        pdb_contents += molecule.to_pdb()
    pdb_contents += "ENDMDL\n"
    with open(filename, "w") as out_file:
        out_file.write(pdb_contents)
    return 0




'''
This function generates a chain ID from an integer index. For example:
0 maps to "A", 1 map to "B", and so on.
After "Z", it continues with "AA", "AB", etc.
'''
def _chain_id_from_index(idx: int) -> str:
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    s = ""
    n = idx
    while True:
        s = letters[n % 26] + s
        n = n // 26 - 1
        if n < 0:
            break
    return s


'''
This function writes a minimal, standards-compliant mmCIF with a single _atom_site loop.
'''
def write_mmcif_file(molecule_list, filename, title="SYSTEM", model=1, box_lengths=None):
    header = [f"data_{title}"]                              # Header for mmCIF file

    # If box_lengths are provided (and it has exactly three values ​​for the x, y, and z axes), the code adds information about the simulation box to the header.
    # This includes the lengths of the box along each axis and the angles between the axes (set to 90 degrees, indicating an orthogonal box).
    if box_lengths is not None and len(box_lengths) == 3:
        a, b, c = box_lengths
        header += [
            "_cell.length_a        {:g}".format(a),
            "_cell.length_b        {:g}".format(b),
            "_cell.length_c        {:g}".format(c),
            "_cell.angle_alpha     90",
            "_cell.angle_beta      90",
            "_cell.angle_gamma     90",
            "_cell.Z_PDB           1",
        ]

    # Defines the header for the loop section of the mmCIF file, which lists the fields (like atom name, type, resiude ID, etc.) that will be included in the atomic data for each molecule.
    loop_head = [
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.pdbx_PDB_model_num",
    ]

    lines = []        # holds atomic data that will be written to this file.
    serial = 1        # Initializes the atom number as 1.

    # For each molecule, this loop checks if the molecule has a chain_id. If it doesn't, it generates one using the _chain_id_from_index() function based on the molecule index (m_idx).
    for m_idx, mol in enumerate(molecule_list):
        chain_id = str(getattr(mol, "chain_id", None) or _chain_id_from_index(m_idx))


        beads = getattr(mol, "beads", None) or getattr(mol, "_beads", None)     # For each molecule, this code attempts to get the list of "beads" (atoms or residues).

        # If beads is not available, this checks if the molecule has a method to_pdb()(for small molecules or test cases) and parses the PDB format manually to extract atom information and append it to lines.
        if beads is None:
            if hasattr(mol, "to_pdb"):
                for line in mol.to_pdb().splitlines():
                    if not line.startswith("ATOM"):
                        continue
                    try:
                        name = line[12:16].strip() or "B"
                        resn = line[17:20].strip() or "RES"
                        resid = int(line[22:26].strip() or "1")
                        x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                    except Exception:
                        continue
                    lines.append(
                        f"ATOM  {serial} X {name} {resn} {chain_id} {resid} "
                        f"{x:.3f} {y:.3f} {z:.3f} 1.00 0.00 {model}"
                    )
                    serial += 1
            continue

        # Creates an iterator for beads. If beads is a dictionary (with .values()), it uses those values; otherwise, it directly uses the beads iterable.
        bead_iter = beads.values() if hasattr(beads, "values") else beads
        resid_counter = 1       # Used to track the residue ID

        for b in bead_iter:
            atom_name = getattr(b, "name", "B")                                            # tries to get the name of the bead. If not found, defaulting to "B".
            resn = getattr(mol, "residue", None) or getattr(mol, "name", None) or "RES"    # checks for the residuename of the molecule or uses the molecule's name, defaulting to "RES".

            # The code tries to extract the residue ID from various potential attributes (i.e., residue_id, resid, chain_position, etc.) of the bead.
            if getattr(b, "residue_id", None) is not None:
                resid_val = getattr(b, "residue_id")
            elif getattr(b, "resid", None) is not None:
                resid_val = getattr(b, "resid")
            elif getattr(b, "chain_position", None) is not None:
                resid_val = getattr(b, "chain_position")
            else:
                resid_val = resid_counter

            # Checks if the bead has a position attribute (should be a list/tuple with x, y, and z coordinates). If no positions are found, it tries _positions as an alternative. If neither is available, it skips this bead.
            pos = getattr(b, "position", None)
            if pos is None:
                pos = getattr(b, "_position", None)
            if pos is None:
                continue

            # Tries to extract the x, y, z coordinates from the position attribute, which could be a list/object/array. If it fails, it tries other ways to get the coordinates, and if that fails too, it skips the bead.
            try:
                x, y, z = float(pos[0]), float(pos[1]), float(pos[2])
            except Exception:
                try:
                    x, y, z = float(pos.x), float(pos.y), float(pos.z)
                except Exception:
                    try:
                        xyz = list(pos.astype(float))
                        x, y, z = xyz[0], xyz[1], xyz[2]
                    except Exception:
                        continue

            # Appends the atom information (formatted in mmCIF format) to lines. The information includes the Atom serial number, element type, atom name ... etc.
            lines.append(
                f"ATOM  {serial} X {atom_name} {resn} {chain_id} {int(resid_val)} "
                f"{x:.3f} {y:.3f} {z:.3f} 1.00 0.00 {model}"
            )
            serial += 1
            resid_counter = int(resid_val) + 1

    # This writes the header, loop section, and atomic data (from lines) to the output file (filename).
    with open(filename, "w") as out_file:
        out_file.write("\n".join(header) + "\n")
        out_file.write("\n".join(loop_head) + "\n")
        out_file.write("\n".join(lines) + "\n")
    return 0



'''
This function acts as a dispatcher, deciding whether to write a PDB or mmCIF file based on the number of beads (atoms) in the molecules or the specified format.
      - format="auto": write CIF if total beads >99,999, else PDB
      - format="cif":  always write CIF
      - format="pdb":  always write PDB
'''
def write_structure_file(molecule_list, filename, title="SYSTEM", model=1, box_lengths=None, format="auto"):
    fmt = format
    if fmt == "auto":
        n_atoms = 0
        for m in molecule_list:
            beads = getattr(m, "beads", None) or getattr(m, "_beads", None) or []
            try:
                n_atoms += len(beads)
            except Exception:
                pass
        fmt = "cif" if n_atoms > 99999 else "pdb"

    if fmt == "cif":        # Depending on the selected format ("cif" or "pdb"), the function calls the appropriate function ( write_mmcif_file or write_pdb_file) to write the structure file.
        return write_mmcif_file(molecule_list, filename, title=title, model=model, box_lengths=box_lengths)
    else:
        return write_pdb_file(molecule_list, filename, title=title, model=model)




'''
The function _to_base36 converts a given integer n into a base-36 string.
The string of characters used for the base-36 conversion includes digits (0-9) and uppercase letters (A-Z), which are 36 possible characters.
'''
def _to_base36(n: int) -> str:
    chars = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if n == 0:          # If the input number n is zero, the function immediately returns "0" as its base-36 representation.
        return "0"
    out = []
    while n > 0:
        n, r = divmod(n, 36)        # Repeatedly divides n by 36. divmod(n, 36) gives both the quotient (n) and the remainder (r).
        out.append(chars[r])
    return "".join(reversed(out))   # The reversed function is used to reverse the list, and join is used to concatenate the digits into a string.



'''
This function handles both decimal and base-36 numbering.
It will use decimal for numbers that fit within the specified width (width), and base-36 for numbers that exceed the decimal limit.
Works for PDB atom serial (5 chars) and resid (4 chars).
'''
def _hybrid36(width: int, n: int) -> str:
    if n is None:       # If n is None, it is set to 0. If nis negative, it is also set to 0, as negative numbers are not typically used in PDB atom serials or residue IDs.
        n = 0
    if n < 0:
        n = 0
    dec = str(n)
    if len(dec) <= width:
        return dec.rjust(width)
    b36 = _to_base36(n)
    if len(b36) > width:
        # If the resulting base-36 string is longer than the specified width, the code keeps only the rightmost width characters to fit within the column width.
        b36 = b36[-width:]
    return b36.rjust(width)



'''
 Write a PDB using hybrid-36 for:
      - atom serial (columns 7-11, width 5)
      - residue id  (columns 23-26, width 4)
    This avoids field-width overflow for systems >100k atoms or >10k residues.

We DO NOT call molecule.to_pdb(); instead, we iterate beads directly.
Expected bead attrs: name (optional), position (or _position), and optional residue_id/resid/chain_position.
Molecule may define residue/name/chain_id.
'''
def write_pdb_file_h36(molecule_list, filename, title="CHAIN", model=1):
    lines = []                              # Initializes a list 'lines' to store the PDB lines.
    lines.append(f"TITLE     {title}")
    lines.append(f"MODEL        {model}")

    serial = 1          # Atom numbers are initialized to 1.

    # This code attempts to get the molecule's chain_id. If it doesn't exist, it generates one using the _chain_id_from_index function (based on the molecule index m_idx).
    for m_idx, mol in enumerate(molecule_list):
        chain_full = getattr(mol, "chain_id", None) or _chain_id_from_index(m_idx)
        chain_id = (str(chain_full) or "A")[0]      # Chain_id limited to 1st character

        # This retrieves the "beads" (atoms or residues) associated with the molecule. If the beads attribute is a dict-like object, .values() is used to iterate over the beads; otherwise, it iterates directly over beads.
        beads = getattr(mol, "beads", None) or getattr(mol, "_beads", None) or []
        bead_iter = beads.values() if hasattr(beads, "values") else beads

        resid_counter = 1       # Initialized to 1. Used to track the residue ID within a  molecule.

        for b in bead_iter:
            name = (getattr(b, "name", "B") or "B")[:4].rjust(4)                                        # atom name attribute is retrieved, right-aligned, and truncated to 4 characters (the width for atom names in PDB)
            resn = (getattr(mol, "residue", None) or getattr(mol, "name", None) or "RES")[:3].rjust(3)  # residue name attribute is retrieved, right-aligned, and truncated to 3 characters (the width for atom names in PDB)

            # This block attempts to retrieve the residue ID for the bead. It checks several potential attributes (residue_id, resid, etc). If none are found, it defaults to resid_counter, which is used to number residues.
            if getattr(b, "residue_id", None) is not None:
                resid_val = getattr(b, "residue_id")
            elif getattr(b, "resid", None) is not None:
                resid_val = getattr(b, "resid")
            elif getattr(b, "chain_position", None) is not None:
                resid_val = getattr(b, "chain_position")
            else:
                resid_val = resid_counter

            # The function tries to retrieve the position of the bead, which should be a 3D coordinate (x, y, z). If no position is found, it skips the bead.
            pos = getattr(b, "position", None)
            if pos is None:
                pos = getattr(b, "_position", None)
            if pos is None:
                continue

            # The position is extracted and converted to floats. This handles cases where the position is a list or array.
            try:
                x, y, z = float(pos[0]), float(pos[1]), float(pos[2])
            except Exception:
                try:
                    x, y, z = float(pos.x), float(pos.y), float(pos.z)
                except Exception:
                    try:
                        xyz = list(pos.astype(float))
                        x, y, z = xyz[0], xyz[1], xyz[2]
                    except Exception:
                        continue

            # --- Hybrid-36 fields ---
            # The atom serial number (serial) and residue ID (resid_val) are converted to hybrid-36 format using the _hybrid36 function.
            # The width for the atom serial is 5 characters, and for the residue ID, it's 4 characters.
            serial_str = _hybrid36(5, serial)
            resid_str  = _hybrid36(4, int(resid_val))

            # PDB ATOM line (fixed columns)
            # 1-6  "ATOM  "
            # 7-11 serial (5)
            # 13-16 atom name (4)
            # 17   altLoc (blank)
            # 18-20 resn (3)
            # 22   chain (1)
            # 23-26 resid (4)
            # 27   iCode (blank)
            # 31-38 x, 39-46 y, 47-54 z, 55-60 occ, 61-66 temp
            line = (
                f"ATOM  {serial_str} {name} {resn} {chain_id}{resid_str}   "
                f"{x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{0.00:6.2f}"
            )
            lines.append(line)

            serial += 1
            resid_counter = int(resid_val) + 1

    lines.append("ENDMDL")
    with open(filename, "w") as out_file:       # write the output.
        out_file.write("\n".join(lines) + "\n")
    return 0

def write_itp_file(polymer, filename):
    """"""
    itp_contents = polymer.to_itp(name=polymer.name)
    with open(filename, "w") as out_file:
        out_file.write(itp_contents)
    return 0


def write_ndx_file(ndx_dict, filename):
    """"""
    ndx_contents = ""
    for group_name, indices in ndx_dict.items():
        ndx_contents += "\n[{}]\n".format(group_name)
        ndx_contents += textwrap.fill("\t".join(indices)) + "\n"
    with open(filename, "w") as out_file:
        out_file.write(ndx_contents)
    return 0
