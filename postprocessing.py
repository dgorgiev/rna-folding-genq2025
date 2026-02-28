
# Loss function
def compute_energy(Q, QS, E, r):
    acc1 = 0
    acc2 = 0
    for i in range(len(Q)):
        qi = float(Q[i])
        acc1 += E[i] * qi
        for j in QS[i]:
            qj = float(Q[j])
            acc2 += qi * qj
    return acc1 + r * acc2/2

def bitstring_to_dotbracket(
    bitstring,
    Q,
    n_bases,
    reverse=True,
    allow_pseudoknots=False,
):
    """
    Convert a bitstring over quartets into a dot-bracket string.

    Parameters
    ----------
    bitstring : str
        Measured bitstring (e.g. "01011"). A '1' means "select quartet i".
    Q : dict[int, {'quartet': ((i,j),(k,l))}] | list[{'quartet': ((i,j),(k,l))}]
        Quartets in model order. If a list, Q[i]['quartet'] must exist.
    n_bases : int
        Length of the RNA sequence (dot-bracket length).
    reverse : bool, default True
        If True, interpret bits in reversed order (to match your earlier use of
        enumerate(reversed(bitstring))).
    allow_pseudoknots : bool, default False
        If False, skip any quartet that shares a base with an already chosen quartet
        or that would create crossing base pairs (pseudoknots), which standard
        dot-bracket cannot represent.

    Returns
    -------
    dot_bracket : str
        A dot-bracket string of length n_bases.
    kept_idxs : list[int]
        Indices of quartets that were kept.
    skipped_idxs : list[int]
        Indices of quartets that were skipped due to conflicts (only if allow_pseudoknots=False).
    """

    def _get_quartet(i):
        v = Q[i]
        return v['quartet'] if isinstance(v, dict) else v['quartet']

    def _pairs_cross(p1, p2):
        (a, b) = (min(p1), max(p1))
        (c, d) = (min(p2), max(p2))
        # crossing iff intervals interleave (standard pseudoknot test)
        return (a < c < b < d) or (c < a < d < b)

    # Normalize bit order/length
    n_quartets = len(Q)
    bits = bitstring[::-1] if reverse else bitstring
    if len(bits) < n_quartets:
        bits = bits.zfill(n_quartets)
    bits = bits[:n_quartets]

    # Collect candidate quartets (indices + pairs)
    candidates = []
    for i, b in enumerate(bits):
        if b == '1':
            ((i1, j1), (i2, j2)) = _get_quartet(i)
            # Enforce (left < right) ordering for each pair
            p_outer = (min(i1, j1), max(i1, j1))
            p_inner = (min(i2, j2), max(i2, j2))
            # Sort quartets by outer left index for deterministic behavior
            left = min(p_outer[0], p_inner[0])
            candidates.append((i, (p_outer, p_inner), left))

    candidates.sort(key=lambda t: t[2])

    # Build non-conflicting set of base pairs
    used_bases = set()
    pairs = []
    kept_idxs, skipped_idxs = [], []

    for idx, (p_out, p_in), _ in candidates:
        p_ok = True

        # base sharing check
        if not allow_pseudoknots:
            for a, b in (p_out, p_in):
                if a in used_bases or b in used_bases:
                    p_ok = False
                    break

        # crossing check
        if p_ok and not allow_pseudoknots:
            for q in pairs:
                if _pairs_cross(p_out, q) or _pairs_cross(p_in, q):
                    p_ok = False
                    break

        if p_ok:
            pairs.extend([p_out, p_in])
            used_bases.update(p_out)
            used_bases.update(p_in)
            kept_idxs.append(idx)
        else:
            skipped_idxs.append(idx)

    # Build dot-bracket
    s = ['.'] * n_bases
    for a, b in pairs:
        if 0 <= a < n_bases and 0 <= b < n_bases:
            s[a] = '('
            s[b] = ')'
        # If out-of-range, silently ignore (or raise if you prefer)

    return ''.join(s), kept_idxs, skipped_idxs

