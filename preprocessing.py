import numpy as np

#-------- API FOR:  Computing Matrix, Q, Quartets, QS, QC --------

def get_pairing_matrix(sequence):
    """Return upper triangular pairing matrix for a given RNA sequence."""
    n = len(sequence)
    matrix = np.zeros((n, n))

    for i in range(n):
        for j in range(i + 1, n):
            if (sequence[i], sequence[j]) in [
                ("G", "C"), ("C", "G"),
                ("A", "U"), ("U", "A"),
                ("G", "U"), ("U", "G")
            ]:
                matrix[i][j] = 1
    return matrix


def find_quartets(matrix):
    """Find all quartets (two consecutive matching pairs)."""
    n = matrix.shape[0]
    quartets = []
    for k in range(n - 1):
        for l in range(k + 2, n):
            if matrix[k][l] == 1 and matrix[k + 1][l - 1] == 1:
                quartets.append(((k, l), (k + 1, l - 1)))
    return quartets


def compute_Q(quartets):
    """
    Compute Q: a dict mapping index -> {'quartet': ((k, l), (k+1, l-1)), 'bit': 0}
    The bit indicates if the quartet is currently used (default 0).
    """
    Q = {}
    for i, q in enumerate(quartets):
        Q[i] = {'quartet': q, 'bit': 0}
    return Q


def compute_QS(Q):
    """Compute the stacking relationships between quartets."""
    QS = {}
    for i, qi in Q.items():
        right_i, left_i = qi['quartet']  # inner base pair of qi
        stackable = []
        for j, qj in Q.items():
            right_j, left_j = qj['quartet']  # outer base pair of qj
            a, b = left_i
            c, d = right_i
            w, x = left_j
            y, z = right_j
            if (c-1 == w and d+1 == x) or (b-1 == z and a+1 == y):
                stackable.append(j)
        QS[i] = stackable
    return QS


def get_bases(quartet):
    (k, l), (k1, l1) = quartet
    return {k, k1, l, l1}

def pairs_cross(p1, p2):
    (i, j) = p1 if p1[0] < p1[1] else (p1[1], p1[0])
    (k, l) = p2 if p2[0] < p2[1] else (p2[1], p2[0])
    # crossing if intervals interleave
    return (i < k < j < l) or (k < i < l < j)

def quartets_conflict(qi, qj, ignore_stacking=False):
    """
    True iff qi and qj intersect (share any base index).
    If ignore_stacking=True, intersections that are exactly stacking adjacency are allowed.
    """
    oi, ini = qi  # outer, inner
    oj, inj = qj

    return ini == oj or oi == inj


def compute_QC(Q):
    """
    Compute QC: the set of conflicting quartets (pairs of indices i, j such that q_i and q_j conflict).
    """
    QC = set()
    for i, qi_data in Q.items():
        for j, qj_data in Q.items():
            if j <= i:
                continue
            qi = qi_data['quartet']
            qj = qj_data['quartet']
            if quartets_conflict(qi, qj):
                QC.add((i, j))
    return QC

#---------------------------------------------------------------------------
