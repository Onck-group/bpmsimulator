def _to_base36(n: int) -> str:
    chars = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if n == 0:
        return "0"
    out = []
    while n > 0:
        n, r = divmod(n, 36)
        out.append(chars[r])
    return "".join(reversed(out))

def hybrid36_serial(n: int, width: int = 5) -> str:
    """
    Hybrid-36 formatter for atom serial numbers.

    Parameters
    ----------
    n : int
        1-based atom index.
    width : int, optional
        Field width; 5 for PDB atom serial.

    Returns
    -------
    str
        Right-aligned decimal if it fits (n <= 99999), otherwise base-36
        right-aligned within the same width.
    """
    if n is None or n < 0:
        n = 0
    dec = str(n)
    if len(dec) <= width:
        return dec.rjust(width)
    b36 = _to_base36(n)
    if len(b36) > width:
        b36 = b36[-width:]  # extremely rare; clamp
    return b36.rjust(width)
