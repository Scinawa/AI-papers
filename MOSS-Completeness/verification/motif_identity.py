"""
Verification 1 -- the motif dictionary (load-bearing lemma).

Claim.  Let f(g) = A_{g(n), g(n-1)} for g in S_n, and let
    S^(k)_f(g_1,...,g_{k-1}) = (1/n!) sum_{gt in S_n} f(gt) prod_{l=1}^{k-1} f(gt g_l).
Put (a_0,b_0) = (n, n-1) and (a_l,b_l) = (g_l(n), g_l(n-1)).  Let H be the directed
multigraph with vertex set W = {a_l, b_l} (m = |W|) and edge multiset {(a_l,b_l)}_{l=0}^{k-1}.
Then
    S^(k)_f(g_1,...,g_{k-1}) = (n-m)!/n! * inj(H, A),
    inj(H,A) = sum over injections psi: W -> [n] of prod_l A_{psi(a_l), psi(b_l)}.

Multi-orbit version.  For f = (f_1,...,f_d) with f_i(g) = A^{(i)}_{g(n),g(n-1)}, the entry
of the k-correlation tensor indexed by (i_0,...,i_{k-1}) equals the same expression with
edge l weighted by A^{(i_l)} -- i.e. an edge-coloured motif count.

Everything here is brute force over S_n; no theory is reused, so this is an independent check.
"""

import math
import random
from itertools import permutations

# ---------------------------------------------------------------- group plumbing

def sym(n):
    """S_n as tuples g with g(i) = g[i-1], i in 1..n."""
    return list(permutations(range(1, n + 1)))


def mul(g, h):
    """(g h)(i) = g(h(i))."""
    return tuple(g[h[i] - 1] for i in range(len(h)))


def edge_of(g, n):
    """The coset g S_{n-2} in S_n/S_{n-2}, as the ordered pair (g(n), g(n-1))."""
    return (g[n - 1], g[n - 2])


# ---------------------------------------------------------------- the two sides

def correlation(As, colours, gs, n, Sn):
    """Brute-force k-correlation entry.

    As      : list of adjacency matrices (dicts (i,j) -> value), one per orbit
    colours : (i_0, ..., i_{k-1}), the orbit index of each of the k factors
    gs      : (g_1, ..., g_{k-1}); the 0-th factor is f(gt) itself
    """
    total = 0.0
    for gt in Sn:
        term = As[colours[0]][edge_of(gt, n)]
        for l, g in enumerate(gs):
            term *= As[colours[l + 1]][edge_of(mul(gt, g), n)]
        total += term
    return total / len(Sn)


def motif(gs, n):
    """Edge multiset and vertex set of the pattern H."""
    edges = [(n, n - 1)] + [edge_of(g, n) for g in gs]
    verts = sorted({v for e in edges for v in e})
    return edges, verts


def inj_count(As, colours, edges, verts, n):
    """sum over injections psi: verts -> [n] of prod_l A^{(colour_l)}_{psi(a_l), psi(b_l)}."""
    total = 0.0
    for image in permutations(range(1, n + 1), len(verts)):
        psi = dict(zip(verts, image))
        term = 1.0
        for l, (a, b) in enumerate(edges):
            term *= As[colours[l]][(psi[a], psi[b])]
            if term == 0.0:
                break
        total += term
    return total


# ---------------------------------------------------------------- test drivers

def random_matrices(n, d, kind, rng):
    """d zero-diagonal adjacency matrices as dicts."""
    As = []
    for _ in range(d):
        A = {}
        for i in range(1, n + 1):
            for j in range(1, n + 1):
                if i == j:
                    continue
                A[(i, j)] = (rng.randint(0, 1) if kind.startswith("01")
                             else round(rng.uniform(-2, 2), 4))
        if kind.endswith("sym"):
            for i in range(1, n + 1):
                for j in range(i + 1, n + 1):
                    A[(j, i)] = A[(i, j)]
        As.append(A)
    return As


def check(n, k, d, kind, trials, rng):
    """Returns (n_checked, n_failed, worst_abs_error)."""
    Sn = sym(n)
    failed, worst = 0, 0.0
    for _ in range(trials):
        As = random_matrices(n, d, kind, rng)
        gs = tuple(rng.choice(Sn) for _ in range(k - 1))
        colours = tuple(rng.randrange(d) for _ in range(k))
        lhs = correlation(As, colours, gs, n, Sn)
        edges, verts = motif(gs, n)
        rhs = math.factorial(n - len(verts)) / math.factorial(n) * inj_count(
            As, colours, edges, verts, n
        )
        err = abs(lhs - rhs)
        worst = max(worst, err)
        if err > 1e-9:
            failed += 1
            print(f"    FAIL n={n} k={k} d={d} kind={kind} edges={edges} lhs={lhs} rhs={rhs}")
    return trials, failed, worst


def check_left_invariance(n, k, d, kind, trials, rng):
    """S^(k) must be unchanged by f(.) -> f(sigmabar .)  (relabelling the nodes)."""
    Sn = sym(n)
    failed, worst = 0, 0.0
    for _ in range(trials):
        As = random_matrices(n, d, kind, rng)
        sb = rng.choice(Sn)
        # left translation of f by sb is relabelling A_{i,j} -> A_{sb(i), sb(j)}
        Bs = [{(i, j): A[(sb[i - 1], sb[j - 1])] for (i, j) in A} for A in As]
        gs = tuple(rng.choice(Sn) for _ in range(k - 1))
        colours = tuple(rng.randrange(d) for _ in range(k))
        a = correlation(As, colours, gs, n, Sn)
        b = correlation(Bs, colours, gs, n, Sn)
        err = abs(a - b)
        worst = max(worst, err)
        if err > 1e-9:
            failed += 1
    return trials, failed, worst


def check_paper_theorems(n, rng):
    """The paper's 'element distinctness' and 'element ordering' theorems, as corollaries
    of the dictionary: repeated g_l collapse when f is 0/1, and the order of G never matters."""
    Sn = sym(n)
    bad_order = bad_distinct = 0
    for _ in range(60):
        As = random_matrices(n, 1, "01sym", rng)
        g1, g2 = rng.choice(Sn), rng.choice(Sn)
        # ordering
        if abs(correlation(As, (0,) * 3, (g1, g2), n, Sn)
               - correlation(As, (0,) * 3, (g2, g1), n, Sn)) > 1e-9:
            bad_order += 1
        # distinctness: S^(3)(g1,g1) == S^(2)(g1) for 0/1 data
        if abs(correlation(As, (0,) * 3, (g1, g1), n, Sn)
               - correlation(As, (0,) * 2, (g1,), n, Sn)) > 1e-9:
            bad_distinct += 1
    return bad_order, bad_distinct


def main():
    rng = random.Random(20260822)
    print("=" * 74)
    print("Verification 1: k-correlation  ==  injective homomorphism count of a motif")
    print("=" * 74)

    ok = True
    print("\n[A] motif dictionary")
    for kind in ("01", "01sym", "weighted", "weighted-sym"):
        for n in (4, 5, 6):
            for k in (1, 2, 3, 4):
                for d in (1, 2):
                    trials = 40 if n < 6 else 12
                    t, f, w = check(n, k, d, kind, trials, rng)
                    ok &= (f == 0)
                    tag = "ok " if f == 0 else "FAIL"
                    print(f"  {tag} kind={kind:<13} n={n} k={k} d={d}  "
                          f"{t - f}/{t} match, max|err|={w:.2e}")

    print("\n[B] left-translation invariance of the correlation")
    for n in (4, 5):
        for k in (2, 3):
            t, f, w = check_left_invariance(n, k, 2, "weighted", 25, rng)
            ok &= (f == 0)
            print(f"  {'ok ' if f == 0 else 'FAIL'} n={n} k={k}  {t - f}/{t} invariant, "
                  f"max|err|={w:.2e}")

    print("\n[C] the paper's element-ordering / element-distinctness theorems")
    for n in (4, 5):
        bo, bd = check_paper_theorems(n, rng)
        ok &= (bo == 0 and bd == 0)
        print(f"  {'ok ' if bo == 0 and bd == 0 else 'FAIL'} n={n}  "
              f"ordering violations={bo}, distinctness violations={bd}")

    print("\n" + "=" * 74)
    print("RESULT:", "ALL CHECKS PASSED" if ok else "FAILURES PRESENT -- lemma is wrong")
    print("=" * 74)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
