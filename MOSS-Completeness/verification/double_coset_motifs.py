r"""
Verification 2 -- what the *doubly-reduced* k-spectrum can see.

The paper restricts G_{k-2} to the seven double-coset representatives of
S_{n-2} \ S_n / S_{n-2}.  Under the motif dictionary (verification 1) each g_l
contributes the single edge (g_l(n), g_l(n-1)).  This script:

  1. checks that the paper's seven elements really are a transversal of
     S_{n-2} \ S_n / S_{n-2}  (brute force, n = 5, 6);
  2. computes the edge each one contributes;
  3. shows the undirected edges they span form the PAW graph
     (triangle {n, n-1, n-2} plus pendant {n-2, n-3});
  4. enumerates, up to isomorphism, the motif families visible to
     (a) the doubly-reduced k-CORRELATIONS  = subgraphs of the paw,
     (b) the doubly-reduced k-SPECTRUM      = (subgraph of paw) + one free
         Fourier edge coming from the un-restricted last argument g_{k-1}.

Both families are finite and independent of n -- which is what makes the
doubly-reduced spectrum provably incomplete (see the note).
"""

from itertools import combinations, permutations

import networkx as nx

# The seven representatives, written as cycle lists in terms of n.
REPS = {
    "()":                 [],
    "(n-1,n)":            [[-1, 0]],
    "(n-2,n-1)":          [[-2, -1]],
    "(n-2,n)":            [[-2, 0]],
    "(n-2,n-1,n)":        [[-2, -1, 0]],
    "(n-2,n,n-1)":        [[-2, 0, -1]],
    "(n-3,n-1)(n-2,n)":   [[-3, -1], [-2, 0]],
}


def perm_from_cycles(cycles, n):
    """Cycles given as offsets from n; returns g as a tuple with g(i) = g[i-1]."""
    p = list(range(1, n + 1))
    for cyc in cycles:
        idx = [n + o for o in cyc]
        for a, b in zip(idx, idx[1:] + idx[:1]):
            p[a - 1] = b
    return tuple(p)


def sym(n):
    return list(permutations(range(1, n + 1)))


def mul(g, h):
    return tuple(g[h[i] - 1] for i in range(len(h)))


def check_transversal(n):
    """Brute force: the seven reps hit every double coset S_{n-2} g S_{n-2} exactly once."""
    Sn = sym(n)
    H = [g for g in Sn if g[n - 1] == n and g[n - 2] == n - 1]   # S_{n-2} fixes n-1 and n
    coset_of = {}
    cosets = []
    for g in Sn:
        if g in coset_of:
            continue
        dc = {mul(mul(h1, g), h2) for h1 in H for h2 in H}
        cid = len(cosets)
        cosets.append(dc)
        for x in dc:
            coset_of[x] = cid
    hit = [coset_of[perm_from_cycles(c, n)] for c in REPS.values()]
    return len(cosets), sorted(hit), len(set(hit))


def rep_edges(n):
    """The ordered pair (g(n), g(n-1)) contributed by each representative."""
    out = {}
    for name, cyc in REPS.items():
        g = perm_from_cycles(cyc, n)
        out[name] = (g[n - 1], g[n - 2])
    return out


def canon(edges):
    """Canonical key of a simple undirected graph given by an edge list (isolated
    vertices dropped), up to isomorphism.  Small graphs only -- brute force."""
    verts = sorted({v for e in edges for v in e})
    m = len(verts)
    best = None
    eset = {frozenset(e) for e in edges if e[0] != e[1]}
    for pi in permutations(range(m)):
        relab = dict(zip(verts, pi))
        key = tuple(sorted(tuple(sorted((relab[a], relab[b]))) for a, b in
                           (tuple(e) for e in eset)))
        if best is None or key < best:
            best = key
    return (m, best)


NAMES = {
    (0, ()): "empty",
    (2, ((0, 1),)): "K2  (edge)",
    (3, ((0, 1), (0, 2))): "P3  (2-path)",
    (4, ((0, 1), (2, 3))): "2K2 (2-matching)",
    (3, ((0, 1), (0, 2), (1, 2))): "K3  (triangle)",
    (4, ((0, 1), (0, 2), (0, 3))): "K1,3 (claw)",
    (4, ((0, 1), (0, 2), (1, 3))): "P4  (3-path)",
    (4, ((0, 1), (0, 2), (0, 3), (1, 2))): "paw (triangle+pendant)",
}


def describe(key):
    return NAMES.get(key, f"<{key[0]} vertices, edges {key[1]}>")


def main():
    print("=" * 74)
    print("Verification 2: the doubly-reduced spectrum sees only a bounded motif family")
    print("=" * 74)

    print("\n[1] are the paper's seven elements a transversal of S_{n-2} \\ S_n / S_{n-2}?")
    ok = True
    for n in (5, 6):
        ncos, hit, ndistinct = check_transversal(n)
        good = (ncos == 7 and ndistinct == 7)
        ok &= good
        print(f"  {'ok ' if good else 'FAIL'} n={n}: {ncos} double cosets, "
              f"the 7 reps land in {ndistinct} distinct ones {hit}")

    print("\n[2] edge contributed by each representative (n = 8 for concreteness)")
    n = 8
    edges = rep_edges(n)
    for name, e in edges.items():
        print(f"      {name:<20} -> ({e[0]},{e[1]})"
              f"   = (n{e[0]-n:+d}, n{e[1]-n:+d})".replace("+0", "  "))

    und = sorted({tuple(sorted(e)) for e in edges.values()})
    verts = sorted({v for e in und for v in e})
    print(f"\n[3] distinct UNDIRECTED edges: {[(a-n, b-n) for a, b in und]}  (offsets from n)")
    print(f"    vertex set = {[v - n for v in verts]}  ->  n, n-1, n-2, n-3")
    paw_key = canon(und)
    print(f"    they span: {describe(paw_key)}")
    is_paw = describe(paw_key).startswith("paw")
    ok &= is_paw
    print(f"    {'ok ' if is_paw else 'FAIL'} the seven reps span exactly the PAW graph")

    print("\n[4a] motifs visible to the doubly-reduced k-CORRELATIONS")
    print("     (base edge {n,n-1} plus any subset of the paw edges)")
    base = (n, n - 1)
    fam_corr = {}
    for r in range(len(und) + 1):
        for sub in combinations(und, r):
            key = canon([base] + list(sub))
            fam_corr.setdefault(key, sub)
    for key in sorted(fam_corr, key=lambda k: (k[0], len(k[1]))):
        print(f"       {describe(key)}")
    print(f"     => {len(fam_corr)} motifs, all on <= 4 vertices")

    print("\n[4b] motifs visible to the doubly-reduced k-SPECTRUM")
    print("     (the above, plus one free edge from the un-restricted last argument)")
    universe = verts + [n - 4, n - 5]          # two fresh vertices for the free edge
    fam_spec = set(fam_corr)
    for r in range(len(und) + 1):
        for sub in combinations(und, r):
            for a, b in combinations(universe, 2):
                fam_spec.add(canon([base] + list(sub) + [(a, b)]))
    maxv = max(k[0] for k in fam_spec)
    maxe = max(len(k[1]) for k in fam_spec)
    print(f"     => {len(fam_spec)} motifs, at most {maxv} vertices and {maxe} edges")
    print(f"     => the family does NOT grow with n: bounded, hence incomplete "
          f"for large n")

    print("\n" + "=" * 74)
    print("RESULT:", "ALL CHECKS PASSED" if ok else "FAILURES PRESENT")
    print("=" * 74)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
