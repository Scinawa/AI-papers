r"""
Verification 5 -- measuring k_max directly (Open Problem 2).

Theory brackets the least k_max for which the k-correlations with k < k_max form a
complete invariant on n-vertex graphs:

        Omega(n)  <=  k_max(n)  <=  min{e, C(n,2)-e} + 1  <=  C(n,2)/2 + 1.

Whether the truth is Theta(n) or Theta(n^2) is open.  By the motif dictionary,
k_max(n) is exactly

    1 + min { m : the counts inj(H, .) over all motifs H with <= m edges
                  separate every pair of non-isomorphic n-vertex graphs }.

This script computes that number exhaustively for n = 4..8 by adding motifs in
order of edge count until the collisions vanish.
"""

import sys
from collections import defaultdict

import networkx as nx

from collisions import (adj_bits, atlas_graphs, augment_to, compile_motif,
                        inj_count)


def motifs_by_edges(max_vertices, max_edges, pool):
    """Motifs (no isolated vertices) with <= max_vertices vertices, grouped by edge count."""
    out = defaultdict(list)
    for g in pool:
        h = g.copy()
        h.remove_nodes_from([v for v in list(h) if h.degree(v) == 0])
        if h.number_of_nodes() == 0 or h.number_of_nodes() > max_vertices:
            continue
        m = h.number_of_edges()
        if m == 0 or m > max_edges:
            continue
        h = nx.convert_node_labels_to_integers(h)
        if not any(nx.is_isomorphic(h, o) for o in out[m]):
            out[m].append(h)
    return out


def measure(n, graphs, pool, cap):
    """Smallest m whose motifs separate all n-vertex graphs; None if not reached by cap."""
    groups = motifs_by_edges(n, cap, pool)
    adjs = [adj_bits(g, n) for g in graphs]
    sig = [() for _ in graphs]
    print(f"\n  n={n}: {len(graphs)} non-isomorphic graphs, "
          f"bounds  n={n} <= k_max <= {n*(n-1)//4 + 1}")
    for m in range(1, cap + 1):
        comp = [compile_motif(h) for h in groups.get(m, [])]
        if comp:
            sig = [s + tuple(inj_count(c, a, n) for c in comp)
                   for s, a in zip(sig, adjs)]
        distinct = len(set(sig))
        collisions = len(graphs) - distinct
        print(f"    motifs with <= {m:>2} edges ({len(groups.get(m, [])):>4} new): "
              f"{collisions:>5} collisions")
        if collisions == 0:
            return m
    return None


def main():
    cap = 12
    print("=" * 74)
    print("Verification 5: exhaustive measurement of k_max(n)")
    print("=" * 74)

    pools = {k: atlas_graphs(k) for k in range(1, 8)}
    all7 = [g for k in range(1, 8) for g in pools[k]]

    results = {}
    for n in (4, 5, 6, 7):
        results[n] = measure(n, pools[n], all7, cap)

    print("\n  building all graphs on 8 nodes...")
    g8 = augment_to(pools[7], 8)
    print(f"  {len(g8)} graphs on 8 nodes")
    results[8] = measure(8, g8, all7 + g8, cap)

    print("\n" + "=" * 74)
    print(f"{'n':>3} {'k_max(n)':>10} {'lower bd n':>12} {'upper bd':>10}")
    for n, m in sorted(results.items()):
        k = "not reached" if m is None else m + 1
        print(f"{n:>3} {str(k):>10} {n:>12} {n*(n-1)//4 + 1:>10}")
    print("=" * 74)
    print("If k_max tracks n rather than n^2/4, the answer to Open Problem 2 is Theta(n).")
    return 0


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    raise SystemExit(main())
