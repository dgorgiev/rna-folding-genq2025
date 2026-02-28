def bitstring_to_fold(Q, bitstring):
    active = [i for i, b in enumerate(bitstring) if b == '1']
    # reconstruct structure from active quartets
    return active
