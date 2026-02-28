from qiskit.quantum_info import SparsePauliOp
import numpy as np
from qiskit.primitives import Sampler
from qiskit_algorithms.minimum_eigensolvers import QAOA
from qiskit_algorithms.optimizers import COBYLA
from qiskit import QuantumCircuit
from qiskit.circuit.library import PauliEvolutionGate


def build_cost_hamiltonian(E, QS, r):
    """
    Build the cost Hamiltonian H_C = Σ e_i Z_i + r Σ_(i,j∈QS) Z_i Z_j
    """
    n = len(E)
    pauli_terms = []
    coeffs = []

    # linear terms
    for i in range(n):
        z = ['I'] * n
        z[i] = 'Z'
        pauli_terms.append(''.join(z))
        coeffs.append(E[i])

    # quadratic terms
    for i in range(n):
        for j in QS.get(i, []):
            if j > i:
                z = ['I'] * n
                z[i], z[j] = 'Z', 'Z'
                pauli_terms.append(''.join(z))
                coeffs.append(r)

    H = SparsePauliOp(pauli_terms, coeffs)
    print("test2")
    return H



def run_qaoa_sampler(H, p=2, shots=1024):
    """
    Build and run a manual QAOA circuit for the given cost Hamiltonian H.
    H: SparsePauliOp
    p: number of QAOA layers
    """
    n = H.num_qubits
    qc = QuantumCircuit(n)
    
    # Start with equal superposition
    qc.h(range(n))

    # Random parameters (could be optimized later)
    gammas = np.linspace(0.1, 0.5, p)
    betas  = np.linspace(0.1, 0.5, p)
    print("hello")
    for layer in range(p):
        # Apply cost Hamiltonian evolution
        qc.append(PauliEvolutionGate(H, time=gammas[layer]), range(n))
        # Apply mixer rotations (X gates)
        qc.rx(2 * betas[layer], range(n))
    print("finish")
    
    # Add measurement
    qc.measure_all()

    # Sample from the circuit
    sampler = Sampler()
    job = sampler.run([qc], shots=shots)
    print("end1")
    result = job.result()
    counts = result[0].data.meas.get("counts", {})
    print("end")
    return counts


