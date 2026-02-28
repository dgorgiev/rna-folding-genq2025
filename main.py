import numpy as np
import preprocessing as prep
from src import quantum_sampler as samp
import RNA
import postprocessing as post


    

def run(input_data, solver_params, extra_arguments):
    """
    Main entry point for preprocessing and quantum execution.
    input_data should contain the RNA sequence (e.g., {'sequence': 'GCAUUGC...'}).
    """

    # Read sequence
    sequences = input_data[:, 0]
    #sequence = sequences[0][:int(len(sequences[0]) / 2)]
    #sequence = "GCGAAUCGCGAAUUGCGCAA"
    sequence = "GCGAAUCGCGAAUUGCG"
    #print(sequences[0])
    print(sequence)
    print(len(sequence))
    
    if sequence is None:
        print("Error: input_data must contain a 'sequence' key.")
        return

    # Classical preprocessing
    matrix = prep.get_pairing_matrix(sequence)
    print("\nPairing matrix:")
    print(matrix)
    quartets = prep.find_quartets(matrix)
    for q in quartets:
        print(q)
    Q = prep.compute_Q(quartets)
    print("Q:")
    print(Q)
    #E = np.random.rand(len(Q))  # placeholder energies
    E = -np.random.uniform(10, 100, len(Q))

    QS = prep.compute_QS(Q)
    print("QS:")
    print(QS)
    r = -100
    H = samp.build_cost_hamiltonian(E, QS, r=r)
    
    # Quantum sampling
    counts, result = samp.run_qaoa_sampler(H, p=2)

    print("counts:")
    print(counts)

    # ViennaRNA postprocessing

    energies = {cfg: post.compute_energy(cfg, QS, E, r) for cfg in counts}
    ranking = sorted(
        energies.items(),
        key=lambda kv: (kv[1], -counts[kv[0]])
    )
    total = sum(counts.values())
    """
    # Print with count and probability
    for rank, (cfg, energy) in enumerate(ranking, 1):
        cnt = counts.get(cfg, 0)        # use the bitstring as the key
        p   = cnt / total if total else 0.0
        print(f"{rank:2d}. {cfg}  E={energy:.3f}  count={cnt}  p={p:.4f}")
        """
    # Rank by least energy (tie-break: higher sample count)
    energies = {cfg: post.compute_energy(cfg, QS, E, r) for cfg in counts}
    ranking = sorted(energies.items(), key=lambda kv: (kv[1], -counts[kv[0]]))
    total = sum(counts.values())

    results = []
    
    # Print with dot-bracket instead of the raw bitstring
    for rank, (cfg, energy) in enumerate(ranking, 1):
        cnt = counts.get(cfg, 0)
        p   = cnt / total if total else 0.0
    
        # Convert bitstring -> dot-bracket
        db, kept, skipped = post.bitstring_to_dotbracket(
            bitstring=cfg,
            Q=Q,
            n_bases=len(sequence),
            reverse=False,              # keep this True if you used reversed(bitstring) elsewhere
            allow_pseudoknots=False    # False => filter out impossible (crossing) pairs
        )
    
        print(f"{rank:2d}. {db}  E={energy:.3f}  count={cnt}  pr={p:.4f}  kept={len(kept):2d}  skipped={len(skipped):2d}")

        # Append structured result
        results.append({
            "rank": rank,
            "dot_bracket": db,
            "energy": energy,
        })
        
    return results[:10]


