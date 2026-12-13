"""Numerical sanity checks for main.tex (NumPy only; not substitutes for proofs).
Run: python3 check_ghz_noise.py

Exact density-matrix simulation of the feed-forward GHZ protocol P_n (seed |+>,
n-1 Bell pairs, fusion CNOTs, Z measurements, prefix-parity X corrections) for
n = 2..5, with an arbitrary noise channel inserted after every gate location
(including the classically controlled corrections). Checks:
  1. correctness of the noiseless protocol (every outcome branch, uniform outcomes);
  2. the single-fault propagation table (harmless / harmful Paulis per location);
  3. Proposition A: exact fidelity under the Z-dephasing instance, and the
     two-sided bound Sigma - Sigma^2 <= 1-F <= Sigma;
  4. Proposition B: first-order coefficients (5n-3)/3 and (26n-28)/15 under
     uniform depolarizing noise;
  5. the Theorem (trace distance <= sum of diamond distances) on random coherent
     and random Pauli noise.
"""
import itertools
import math
import numpy as np

rng = np.random.default_rng(20261106)
TOL = 1e-9
counts = {}


def require(ok, category):
    assert ok, category
    counts[category] = counts.get(category, 0) + 1


I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
Hd = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)
CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)
PAULI1 = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}
PAULI2 = {p + q: np.kron(PAULI1[p], PAULI1[q]) for p in 'IXYZ' for q in 'IXYZ'}
NONTRIV1 = ['X', 'Y', 'Z']
NONTRIV2 = [s for s in PAULI2 if s != 'II']


# --------------------------------------------------------------------------
# Protocol layout.  Qubit 0 is the seed d, qubits (2i-1, 2i) are the Bell pair
# (a_i, b_i), i = 1..n-1.  Output register out_1 = d, out_j = b_{j-1}.
# A location is ('kind', i, [qubits]); gate locations come first (circuit
# order), then the n-1 correction locations on out_2..out_n.
# --------------------------------------------------------------------------
def layout(n):
    q = 2 * n - 1
    a = [2 * i - 1 for i in range(1, n)]
    b = [2 * i for i in range(1, n)]
    out = [0] + b
    locs = ([('H', 0, [0])]
            + [('H', i + 1, [a[i]]) for i in range(n - 1)]
            + [('BELL', i + 1, [a[i], b[i]]) for i in range(n - 1)]
            + [('FUSE', i + 1, [out[i], a[i]]) for i in range(n - 1)])
    corr = [('CORR', j + 1, [j]) for j in range(1, n)]  # acts on reduced register
    return q, a, out, locs, corr


def act(T, G, axes):
    """Contract the input legs of G (2^t x 2^t) with the given axes of tensor T."""
    t = len(axes)
    Gt = np.asarray(G, dtype=complex).reshape((2,) * (2 * t))
    T2 = np.tensordot(Gt, T, axes=(list(range(t, 2 * t)), axes))
    return np.moveaxis(T2, list(range(t)), axes)


def channel(rho, kraus, targets, nq):
    right = [nq + t for t in targets]
    return sum(act(act(rho, K, targets), K.conj(), right) for K in kraus)


def run(n, noise):
    """noise(k, loc) -> list of local Kraus operators or None.
    Returns the output density matrix on out_1..out_n and the outcome distribution."""
    q, a, out, locs, corr = layout(n)
    rho = np.zeros((2,) * (2 * q), dtype=complex)
    rho[(0,) * (2 * q)] = 1.0
    for k, loc in enumerate(locs):
        G = Hd if loc[0] == 'H' else CNOT
        rho = channel(rho, [G], loc[2], q)
        kr = noise(k, loc)
        if kr is not None:
            rho = channel(rho, kr, loc[2], q)
    outrho = np.zeros((2,) * (2 * n), dtype=complex)
    probs = {}
    for m in itertools.product((0, 1), repeat=n - 1):
        idx = [slice(None)] * (2 * q)
        for i, ai in enumerate(a):
            idx[ai] = m[i]
            idx[q + ai] = m[i]
        r = rho[tuple(idx)]  # projected and reduced: axes = out_1..out_n (both sides)
        probs[m] = float(np.real(np.trace(r.reshape(2 ** n, 2 ** n))))
        c = 0
        for j in range(1, n):
            c ^= m[j - 1]  # c_{j+1} = m_1 + ... + m_j  (0-based out index j)
            r = channel(r, [X if c else I2], [j], n)
            kr = noise(len(locs) + j - 1, corr[j - 1])
            if kr is not None:
                r = channel(r, kr, [j], n)
        outrho = outrho + r
    return outrho.reshape(2 ** n, 2 ** n), probs


def ghz(n):
    v = np.zeros(2 ** n, dtype=complex)
    v[0] = v[-1] = 1 / math.sqrt(2)
    return v


def fidelity(n, rho):
    g = ghz(n)
    return float(np.real(g.conj() @ rho @ g))


def trace_distance(n, rho):
    g = ghz(n)
    return 0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(rho - np.outer(g, g.conj())))))


def no_noise(k, loc):
    return None


def nlocs(n):
    q, a, out, locs, corr = layout(n)
    return len(locs) + len(corr), locs + corr


# --------------------------------------------------------------------------
# 1. Correctness.
# --------------------------------------------------------------------------
for n in range(2, 6):
    rho, probs = run(n, no_noise)
    require(abs(fidelity(n, rho) - 1) < TOL, 'Noiseless output is GHZ_n')
    require(all(abs(p - 2.0 ** -(n - 1)) < TOL for p in probs.values()),
            'Noiseless outcomes are uniform')
    # location counts N_1 = 2n-1, N_2 = 2n-2
    L, allocs = nlocs(n)
    n1 = sum(1 for l in allocs if len(l[2]) == 1)
    n2 = sum(1 for l in allocs if len(l[2]) == 2)
    require(n1 == 2 * n - 1 and n2 == 2 * n - 2, 'Location counts N_1, N_2')


# --------------------------------------------------------------------------
# 2. Single-fault propagation table.
# --------------------------------------------------------------------------
def predicted_harmless(loc, pauli):
    kind, i, _ = loc
    if kind == 'H':
        return pauli == 'X'
    if kind == 'BELL':
        return pauli in ('XX', 'YY', 'ZZ')
    if kind == 'FUSE':
        return pauli == 'IZ' or (i == 1 and pauli in ('XX', 'XY'))
    if kind == 'CORR':
        return False
    raise ValueError(kind)


for n in range(2, 6):
    L, allocs = nlocs(n)
    harm1 = 0.0
    harm2 = 0.0
    for k, loc in enumerate(allocs):
        paulis = NONTRIV1 if len(loc[2]) == 1 else NONTRIV2
        table = PAULI1 if len(loc[2]) == 1 else PAULI2
        for p in paulis:
            def noise(kk, ll, k=k, P=table[p]):
                return [P] if kk == k else None
            rho, _ = run(n, noise)
            F = fidelity(n, rho)
            require(min(abs(F), abs(F - 1)) < TOL, 'Single Pauli fault gives F in {0,1}')
            require((F > 0.5) == predicted_harmless(loc, p), 'Propagation table entry')
            if F < 0.5:
                if len(loc[2]) == 1:
                    harm1 += 1 / 3
                else:
                    harm2 += 1 / 15
    require(abs(harm1 - (5 * n - 3) / 3) < TOL, 'Depolarizing 1q coefficient (5n-3)/3')
    require(abs(harm2 - (26 * n - 28) / 15) < TOL, 'Depolarizing 2q coefficient (26n-28)/15')

# Random multi-fault Pauli patterns still give F in {0,1} (Pauli-faults lemma).
for n in range(2, 6):
    L, allocs = nlocs(n)
    for _ in range(20):
        pattern = {}
        for k, loc in enumerate(allocs):
            if rng.random() < 0.4:
                tab = PAULI1 if len(loc[2]) == 1 else PAULI2
                pattern[k] = tab[rng.choice(list(tab))]
        def noise(kk, ll, pattern=pattern):
            return [pattern[kk]] if kk in pattern else None
        F = fidelity(n, run(n, noise)[0])
        require(min(abs(F), abs(F - 1)) < TOL, 'Multi-fault Pauli pattern gives F in {0,1}')


# --------------------------------------------------------------------------
# 3. Proposition A: Z-dephasing instance (Z on the gate qubit / CNOT control).
# --------------------------------------------------------------------------
def dephasing(e, e2):
    def noise(k, loc):
        if len(loc[2]) == 1:
            return [math.sqrt(1 - e) * I2, math.sqrt(e) * Z]
        return [math.sqrt(1 - e2) * np.eye(4), math.sqrt(e2) * np.kron(Z, I2)]
    return noise


for n in range(2, 6):
    N1, N2 = 2 * n - 1, 2 * n - 2
    for e, e2 in [(0.01, 0.02), (0.05, 0.0), (0.0, 0.07), (0.2, 0.3), (0.003, 0.001)]:
        rho, _ = run(n, dephasing(e, e2))
        F = fidelity(n, rho)
        exact = 0.5 * (1 + (1 - 2 * e) ** N1 * (1 - 2 * e2) ** N2)
        require(abs(F - exact) < 1e-8, 'Prop A exact fidelity formula')
        S = N1 * e + N2 * e2
        require(S - S * S - 1e-12 <= 1 - F <= S + 1e-12, 'Prop A two-sided bound')
        D = trace_distance(n, rho)
        require(1 - F <= D + 1e-9 <= S + 1e-9, 'Theorem under dephasing instance')


# --------------------------------------------------------------------------
# 4. Proposition B: uniform depolarizing, first-order coefficients.
# --------------------------------------------------------------------------
def depolarizing(e, e2):
    def noise(k, loc):
        if len(loc[2]) == 1:
            return [math.sqrt(1 - e) * I2] + [math.sqrt(e / 3) * PAULI1[p] for p in NONTRIV1]
        return [math.sqrt(1 - e2) * np.eye(4)] + [math.sqrt(e2 / 15) * PAULI2[p] for p in NONTRIV2]
    return noise


for n in range(2, 6):
    N1, N2 = 2 * n - 1, 2 * n - 2
    c1, c2 = (5 * n - 3) / 3, (26 * n - 28) / 15
    for t in (2e-3, 5e-4):
        F = fidelity(n, run(n, depolarizing(t, 0.0))[0])
        require(abs((1 - F) / t - c1) <= 1.5 * N1 ** 2 * t, 'Prop B 1q coefficient (finite diff.)')
        F = fidelity(n, run(n, depolarizing(0.0, t))[0])
        require(abs((1 - F) / t - c2) <= 1.5 * N2 ** 2 * t, 'Prop B 2q coefficient (finite diff.)')
        F = fidelity(n, run(n, depolarizing(t, t))[0])
        S = (N1 + N2) * t
        require(abs((1 - F) - (c1 + c2) * t) <= 1.5 * S * S, 'Prop B remainder bound')
        require(1 - F <= S + 1e-12, 'Theorem under depolarizing')


# --------------------------------------------------------------------------
# 5. Theorem on random noise.
# --------------------------------------------------------------------------
def rand_herm(d):
    A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Hm = (A + A.conj().T) / 2
    w = np.linalg.eigvalsh(Hm)
    return Hm / max(abs(w))  # eigenvalues in [-1, 1]


def expm_herm(Hm, theta):
    w, V = np.linalg.eigh(Hm)
    return (V * np.exp(-1j * theta * w)) @ V.conj().T


for n in range(2, 6):
    L, allocs = nlocs(n)
    for trial in range(15):
        # coherent errors exp(-i theta Hm), ||Hm|| <= 1: diamond distance <= sin(theta)
        thetas = rng.uniform(0, 0.12, size=L)
        unis = {}
        for k, loc in enumerate(allocs):
            d = 2 ** len(loc[2])
            unis[k] = expm_herm(rand_herm(d), thetas[k])
        def noise(kk, ll, unis=unis):
            return [unis[kk]]
        rho, _ = run(n, noise)
        F, D = fidelity(n, rho), trace_distance(n, rho)
        bound = float(np.sum(np.sin(thetas)))
        require(1 - F <= D + 1e-9, 'Infidelity <= trace distance (coherent)')
        require(D <= bound + 1e-9, 'Theorem: trace distance <= sum sin(theta) (coherent)')
        # random Pauli channels: diamond distance = 1 - q_I
        es = rng.uniform(0, 0.05, size=L)
        chans = {}
        for k, loc in enumerate(allocs):
            tab = PAULI1 if len(loc[2]) == 1 else PAULI2
            names = [s for s in tab if set(s) != {'I'}]
            w = rng.dirichlet(np.ones(len(names))) * es[k]
            chans[k] = [math.sqrt(1 - es[k]) * np.eye(2 ** len(loc[2]))] + \
                       [math.sqrt(wi) * tab[s] for wi, s in zip(w, names)]
        def noise2(kk, ll, chans=chans):
            return chans[kk]
        rho, _ = run(n, noise2)
        F, D = fidelity(n, rho), trace_distance(n, rho)
        require(1 - F <= D + 1e-9, 'Infidelity <= trace distance (Pauli)')
        require(D <= float(es.sum()) + 1e-9, 'Theorem: trace distance <= sum(1-q_I) (Pauli)')

for k, v in counts.items():
    print(f'{v:5d}  {k}')
print('All checks passed.')
