r"""
Verification 4 -- the weighted case, where the conjecture is still open.

By the motif dictionary, span{ k-correlations : k <= D } is exactly the space of
S_n-invariant polynomials of degree <= D in the entries of A.  So the conjecture,
read literally (all complex-valued f on S_n/S_{n-2}, not just 0/1), says

    beta_sep( S_n acting on R^{C(n,2)} )  =  O(n^2),

i.e. invariants of degree D = C(n,2) already separate S_n-orbits of *weighted*
graphs.  The note proves two endpoints -- r = 2 distinct values (the 0/1 theorem)
and all-values-distinct -- plus an unconditional O(n^2 r) = O(n^4) bound.  The
middle is open.

Two experiments:

  [rank]   the Jacobian of Psi_D at a generic point.  If rank < C(n,2) then Psi_D
           collapses a positive-dimensional set and degree D is provably too
           small -- a hard lower bound on beta_sep, obtained cheaply.
  [search] gradient descent from many restarts looking for phi2 off the orbit of
           phi1 with matching degree-<=D invariants.  A residual driven to ~0 at
           positive orbit-distance would DISPROVE the O(n^2) form.

Usage:  python3 weighted_separating_degree.py [--restarts R] [--deep]
"""

import argparse
from itertools import combinations, permutations

import numpy as np
from scipy.optimize import minimize

# ---------------------------------------------------------------- invariant basis

def pair_index(n):
    pairs = list(combinations(range(n), 2))
    return pairs, {p: i for i, p in enumerate(pairs)}


def perm_action(n):
    """For each pi in S_n, the induced permutation of the C(n,2) edge-coordinates."""
    pairs, idx = pair_index(n)
    return np.array([[idx[tuple(sorted((pi[a], pi[b])))] for a, b in pairs]
                     for pi in permutations(range(n))])


def exponent_orbits(n, D):
    """Canonical representatives of S_n-orbits of exponent vectors, 1 <= |m| <= D."""
    pairs, _ = pair_index(n)
    N, acts = len(pairs), perm_action(n)
    seen, reps = set(), []

    def rec(i, left, cur):
        if i == N:
            m = np.array(cur)
            if m.sum() == 0:
                return
            best = min(tuple(m[a]) for a in acts)
            if best not in seen:
                seen.add(best)
                reps.append(np.array(best, dtype=np.int64))
            return
        for e in range(left + 1):
            cur.append(e)
            rec(i + 1, left - e, cur)
            cur.pop()

    rec(0, D, [])
    return reps, acts


class Basis:
    """Psi_D(phi)_r = sum_{pi in S_n} prod_e phi_e ^ (pi.m_r)_e, evaluated in one pass."""

    def __init__(self, n, D):
        reps, acts = exponent_orbits(n, D)
        self.n, self.D, self.N = n, D, n * (n - 1) // 2
        self.acts, self.R = acts, len(reps)
        rows, mult, group = [], [], []
        for r, m in enumerate(reps):
            counts = {}
            for a in acts:
                counts[tuple(m[a])] = counts.get(tuple(m[a]), 0) + 1
            for vec, c in counts.items():
                rows.append(vec)
                mult.append(c)
                group.append(r)
        self.EXP = np.array(rows, dtype=np.int64)          # (T, N)
        self.MULT = np.array(mult, dtype=float)            # (T,)
        self.GROUP = np.array(group, dtype=np.int64)       # (T,)
        self.cols = np.arange(self.N)

    def _terms(self, phi):
        powers = phi[:, None] ** np.arange(self.D + 1)[None, :]     # (N, D+1)
        return (powers[self.cols[None, :], self.EXP]).prod(axis=1) * self.MULT

    def value(self, phi):
        return np.bincount(self.GROUP, weights=self._terms(phi), minlength=self.R)

    def jacobian(self, phi):
        t = self._terms(phi)
        J = np.zeros((self.R, self.N))
        safe = np.where(np.abs(phi) < 1e-12, 1e-12, phi)
        for e in range(self.N):
            J[:, e] = np.bincount(self.GROUP,
                                  weights=t * self.EXP[:, e] / safe[e],
                                  minlength=self.R)
        return J


def orbit_distance(phi, target, acts):
    return float(min(np.linalg.norm(phi - target[a]) for a in acts))


# ---------------------------------------------------------------- experiments

def rank_probe(basis, rng, trials=3):
    """Generic rank of dPsi_D.  rank < N  =>  degree D provably cannot separate."""
    best = 0
    for _ in range(trials):
        phi = rng.uniform(0.4, 1.9, basis.N) * rng.choice([-1.0, 1.0], basis.N)
        best = max(best, int(np.linalg.matrix_rank(basis.jacobian(phi), tol=1e-8)))
    return best


def search(basis, rng, restarts, delta=0.5, phi1=None):
    """Look for phi2 off the orbit of phi1 with matching degree-<=D invariants.

    Returns (phi1, best) where best is None or (residual^2, orbit_distance, phi2)."""
    N, acts = basis.N, basis.acts
    if phi1 is None:
        phi1 = np.round(rng.uniform(-1.5, 1.5, N), 3)
    I1 = basis.value(phi1)
    scale = 1.0 + np.abs(I1)

    def obj(x):
        r = (basis.value(x) - I1) / scale
        d = orbit_distance(x, phi1, acts)
        pen = max(0.0, delta - d)
        g = (basis.jacobian(x) / scale[:, None]).T @ (2.0 * r)
        return float(r @ r) + 50.0 * pen ** 2, g

    best = None
    for _ in range(restarts):
        x0 = phi1[acts[rng.integers(len(acts))]] + rng.normal(0, 1.1, N)
        res = minimize(obj, x0, jac=True, method="L-BFGS-B",
                       options={"maxiter": 3000, "ftol": 1e-18, "gtol": 1e-14})
        x = res.x
        r = (basis.value(x) - I1) / scale
        rr, d = float(r @ r), orbit_distance(x, phi1, acts)
        if d >= delta and (best is None or rr < best[0]):
            best = (rr, d, x)
    return phi1, best


def report(n, D, rng, restarts, refs=6):
    """Several independent reference points phi1, each with `restarts` descents.

    A single reference point is not enough: whether a degree-D collision exists can
    depend on phi1, so the search is repeated and the best (smallest) residual kept."""
    basis = Basis(n, D)
    rk = rank_probe(basis, rng)
    verdict = "TOO SMALL (rank deficient)" if rk < basis.N else "full rank"
    best = None
    for _ in range(refs):
        _, cand = search(basis, rng, restarts)
        if cand is not None and (best is None or cand[0] < best[0]):
            best = cand
    if best is None:
        tail = "no off-orbit point found"
    else:
        flag = "  <-- COUNTEREXAMPLE" if best[0] < 1e-14 else ""
        tail = f"best off-orbit residual {best[0]:.2e} at distance {best[1]:.2f}{flag}"
    print(f"    D={D:>2}  {basis.R:>5} invariants   rank {rk}/{basis.N} ({verdict})   {tail}")
    return rk, (best[0] if best else float("inf"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--restarts", type=int, default=25)
    ap.add_argument("--deep", action="store_true", help="also sweep n=5 (slow)")
    ap.add_argument("--seed", type=int, default=20260822)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    print("=" * 78)
    print("Verification 4: is beta_sep = O(n^2) for WEIGHTED graphs?  (open problem)")
    print("=" * 78)

    print("\n[A] sanity: invariants are constant on orbits and separate random pairs")
    for n, D in ((3, 3), (4, 6)):
        b = Basis(n, D)
        phi = rng.uniform(-1.5, 1.5, b.N)
        I = b.value(phi)
        var = max(float(np.max(np.abs(b.value(phi[a]) - I))) for a in b.acts)
        sep = float(np.max(np.abs(b.value(rng.uniform(-1.5, 1.5, b.N)) - I)))
        ok = var < 1e-8 and sep > 1e-6
        print(f"  {'ok ' if ok else 'FAIL'} n={n} D={D}: orbit-variation {var:.2e}, "
              f"random-pair separation {sep:.2e}")
        # analytic jacobian against finite differences
        J, h = b.jacobian(phi), 1e-6
        Jn = np.column_stack([(b.value(phi + h * np.eye(b.N)[i]) -
                               b.value(phi - h * np.eye(b.N)[i])) / (2 * h)
                              for i in range(b.N)])
        err = float(np.max(np.abs(J - Jn)) / (1 + np.max(np.abs(J))))
        print(f"  {'ok ' if err < 1e-5 else 'FAIL'} n={n} D={D}: "
              f"analytic vs numerical Jacobian, rel err {err:.2e}")

    ns = [3, 4] + ([5] if args.deep else [])
    for n in ns:
        Dmax = n * (n - 1) // 2
        print(f"\n[B] n={n}   C(n,2) = {Dmax}   (the conjectured threshold)")
        refs = 6 if n <= 4 else 3
        for D in range(2, Dmax + 1):
            report(n, D, rng, args.restarts, refs=refs)

    print("\n" + "=" * 78)
    print("Reading the output:")
    print("  rank < C(n,2)        -> degree D provably insufficient (hard lower bound)")
    print("  residual >~ 1e-3     -> no counterexample found at that degree")
    print("  residual ~ 1e-15     -> candidate counterexample; inspect before believing")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
