r"""
Verification 6 -- the REDUCED k-spectrum (not the doubly-reduced one).

The reduced k-spectrum replaces r^(k) by its right-S_{n-2} average
    s^(k)(G_{k-2}, sigma) = f(sigma)/|H| * sum_{h in H} prod_{l=1}^{k-2} f(sigma h g_l),
and reports  hat_s^dagger hat_f,  the Fourier transform of the cross-correlation
    (s * f)(x) = 1/n! sum_sigma s(sigma) f(sigma x).

Checked here by brute force over S_n (structure theorem):

  (a) s^(k)(G_{k-2}, .) depends on G_{k-2} only through the isomorphism class of the
      EDGE-ROOTED PATTERN P = root (n,n-1) plus the k-2 edges (g_l(n), g_l(n-1));
  (b) s^(k)(P, sigma) = A_uv * (density of P rooted at the ordered edge (u,v));
  (c) (s * f) is bi-H-invariant, hence at most 7 scalars per argument (4 for undirected
      data, where T_1 = T_2, T_3 = T_5 and T_4 = T_6);
  (d) those 7 values are sum_{u!=v} S_P(u,v) T_t(u,v) for explicit local statistics T_t;

and the completeness theorem

  (B) (s * f)(identity) = S^(k-1)(G_{k-2}) exactly, for 0/1 data,

whose corollary is that the reduced k-spectrum contains every motif count with <= k-1 edges
and is therefore COMPLETE at k = C(n,2)+1 -- unlike the doubly-reduced spectrum.

Then it counts the arguments N_k and measures k_max^red(n).
"""

import math
import random
import sys
import time
from itertools import permutations

import networkx as nx

from collisions import atlas_graphs
from motif_identity import correlation, edge_of, mul, sym

# ---------------------------------------------------------------- brute force over S_n

def subgroup_H(n, Sn):
    """S_{n-2} embedded in S_n: fixes n-1 and n."""
    return [h for h in Sn if h[n - 1] == n and h[n - 2] == n - 1]


def make_f(A, n):
    return lambda g: A[(g[n - 1], g[n - 2])]


def s_bruteforce(A, n, H, G, sigma):
    f = make_f(A, n)
    return f(sigma) * sum(
        math.prod(f(mul(mul(sigma, h), g)) for g in G) for h in H) / len(H)


def s_star_f(A, n, Sn, H, G, x):
    f = make_f(A, n)
    return sum(s_bruteforce(A, n, H, G, sig) * f(mul(sig, x)) for sig in Sn) / len(Sn)


def double_coset_reps(n):
    def cyc(cycles):
        p = list(range(1, n + 1))
        for c in cycles:
            for i in range(len(c)):
                p[c[i] - 1] = c[(i + 1) % len(c)]
        return tuple(p)
    return [("()", cyc([])),
            ("(n-1,n)", cyc([[n - 1, n]])),
            ("(n-2,n-1)", cyc([[n - 2, n - 1]])),
            ("(n-2,n)", cyc([[n - 2, n]])),
            ("(n-2,n-1,n)", cyc([[n - 2, n - 1, n]])),
            ("(n-2,n,n-1)", cyc([[n - 2, n, n - 1]])),
            ("(n-3,n-1)(n-2,n)", cyc([[n - 3, n - 1], [n - 2, n]]))]


def random_graph(n, p, rng):
    A = {}
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            A[(i, j)] = A[(j, i)] = 1 if rng.random() < p else 0
    for i in range(1, n + 1):
        A[(i, i)] = 0
    return A


def A_to_adj(A, n):
    """Zero-indexed bitmask adjacency: host node i+1 <-> bit i."""
    return [sum(1 << (j - 1) for j in range(1, n + 1) if A[(i, j)]) for i in range(1, n + 1)]


# ---------------------------------------------------------------- fast motif side

def compile_rooted(edges):
    """Vertex order starting with the two root vertices, then BFS. Zero-indexed pattern.

    edges[0] is the root, given as an ORDERED pair. Returns (back, size, n_free)."""
    P = nx.Graph()
    P.add_nodes_from({x for e in edges for x in e})
    P.add_edges_from(e for e in edges if e[0] != e[1])
    r1, r2 = edges[0]
    order, seen = [r1, r2], {r1, r2}
    frontier = [r1, r2]
    while frontier:
        v = frontier.pop(0)
        for u in sorted(P[v]):
            if u not in seen:
                seen.add(u); order.append(u); frontier.append(u)
    for v in sorted(P.nodes()):                      # other components
        if v not in seen:
            seen.add(v); order.append(v); fr = [v]
            while fr:
                w = fr.pop(0)
                for u in sorted(P[w]):
                    if u not in seen:
                        seen.add(u); order.append(u); fr.append(u)
    pos = {v: i for i, v in enumerate(order)}
    back = [[pos[u] for u in P[v] if pos[u] < pos[v]] for v in order]
    return back, len(order), len(order) - 2


def rooted_counts(compiled, adj, n):
    """counts[(u,v)] = number of injective edge-preserving placements with root -> (u,v).

    One backtracking pass per root pair; the root edge constraint sits in back[1]."""
    back, size, _ = compiled
    assign = [0] * size
    full = (1 << n) - 1
    out = {}

    def rec(i, used):
        if i == size:
            return 1
        cand = ~used & full
        for u in back[i]:
            cand &= adj[assign[u]]
        tot = 0
        while cand:
            low = cand & -cand
            assign[i] = low.bit_length() - 1
            tot += rec(i + 1, used | low)
            cand ^= low
        return tot

    for u in range(n):
        m = adj[u]
        while m:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            assign[0], assign[1] = u, v
            c = rec(2, (1 << u) | (1 << v))
            if c:
                out[(u, v)] = c
    return out


def reduced_entries(adj, n, compiled):
    """The 7 reduced k-spectrum scalars for one edge-rooted pattern."""
    _, _, nfree = compiled
    denom = math.perm(n - 2, nfree)
    deg = [bin(a).count("1") for a in adj]
    E2 = sum(deg)
    out = [0.0] * 7
    for (u, v), c in rooted_counts(compiled, adj, n).items():
        S = c / denom
        du = (deg[u] - 1) / (n - 2)
        dv = (deg[v] - 1) / (n - 2)
        far = (E2 - 2 * deg[u] - 2 * deg[v] + 2) / ((n - 2) * (n - 3))
        for t, T in enumerate((1.0, 1.0, du, dv, du, dv, far)):
            out[t] += S * T
    return [x / (n * (n - 1)) for x in out]


def rooted_density_slow(A, n, edges, u, v):
    """Reference implementation of s(P, sigma), straight from the definition."""
    root = edges[0]
    free = sorted({x for e in edges for x in e} - set(root))
    hosts = [w for w in range(1, n + 1) if w not in (u, v)]
    tot = cnt = 0
    for image in permutations(hosts, len(free)):
        phi = dict(zip(free, image))
        phi[root[0]], phi[root[1]] = u, v
        tot += math.prod(A[(phi[a], phi[b])] for a, b in edges[1:])
        cnt += 1
    return A[(u, v)] * tot / max(cnt, 1)


def pattern_of(G, n):
    """Edge-rooted pattern of the argument G_{k-2}, in 1-based host labels."""
    return [(n, n - 1)] + [edge_of(g, n) for g in G]


# ---------------------------------------------------------------- rooted-pattern census

def _match(a, b):
    return a["r"] == b["r"]


def rooted_graph(P, r1, r2):
    g = nx.Graph()
    g.add_nodes_from(P.nodes())
    g.add_edges_from(P.edges())
    for x in g:
        g.nodes[x]["r"] = "a" if x == r1 else ("b" if x == r2 else "x")
    return g


def census_rooted_patterns(max_vertices, max_edges, pool):
    """Isomorphism classes of edge-rooted patterns, grouped by edge count."""
    buckets, by_edges = {}, {}
    for g in pool:
        h = g.copy()
        h.remove_nodes_from([x for x in list(h) if h.degree(x) == 0])
        if not (0 < h.number_of_nodes() <= max_vertices):
            continue
        m = h.number_of_edges()
        if m == 0 or m > max_edges:
            continue
        h = nx.convert_node_labels_to_integers(h)
        for a, b in h.edges():
            for r1, r2 in ((a, b), (b, a)):
                rg = rooted_graph(h, r1, r2)
                key = (h.number_of_nodes(), m,
                       nx.weisfeiler_lehman_graph_hash(rg, node_attr="r", iterations=2))
                bucket = buckets.setdefault(key, [])
                if not any(nx.is_isomorphic(rg, o, node_match=_match) for o in bucket):
                    bucket.append(rg)
                    edges = [(r1, r2)] + [(x, y) for x, y in h.edges()
                                          if {x, y} != {r1, r2}]
                    by_edges.setdefault(m, []).append(edges)
    return by_edges


# ---------------------------------------------------------------- checks

def check_structure(n, rng, trials=4):
    Sn, H = sym(n), None
    H = subgroup_H(n, Sn)
    reps = double_coset_reps(n)
    ok = True
    for _ in range(trials):
        A = random_graph(n, 0.6, rng)
        adj = A_to_adj(A, n)
        G = tuple(rng.choice(Sn) for _ in range(rng.choice([1, 2])))
        edges = pattern_of(G, n)
        compiled = compile_rooted([(a - 1, b - 1) for a, b in edges])
        # (b) s from the group definition vs. the rooted density, both slow and fast
        w_slow = w_fast = 0.0
        counts = rooted_counts(compiled, adj, n)
        denom = math.perm(n - 2, compiled[2])
        for _ in range(6):
            sig = rng.choice(Sn)
            u, v = edge_of(sig, n)
            grp = s_bruteforce(A, n, H, G, sig)
            w_slow = max(w_slow, abs(grp - rooted_density_slow(A, n, edges, u, v)))
            w_fast = max(w_fast, abs(grp - counts.get((u - 1, v - 1), 0) / denom))
        # (c)+(d) the seven entries, group side vs. motif side
        grp7 = [s_star_f(A, n, Sn, H, G, x) for _, x in reps]
        mot7 = reduced_entries(adj, n, compiled)
        d = max(abs(a - b) for a, b in zip(grp7, mot7))
        good = w_slow < 1e-12 and w_fast < 1e-12 and d < 1e-12
        ok &= good
        print(f"    |G|={len(G)}  |s - density| slow {w_slow:.1e} fast {w_fast:.1e}   "
              f"max|group - motif| over the 7 entries {d:.1e}  {'ok' if good else 'FAIL'}")
    return ok


def check_completeness_identity(n, rng):
    Sn = sym(n)
    H = subgroup_H(n, Sn)
    e = tuple(range(1, n + 1))

    def cyc(cs):
        p = list(range(1, n + 1))
        for c in cs:
            for i in range(len(c)):
                p[c[i] - 1] = c[(i + 1) % len(c)]
        return tuple(p)

    cases = [("K2   (1 edge)", ()),
             ("P3   (2 edges)", (cyc([[n - 2, n - 1]]),)),
             ("2K2  (2 edges)", (cyc([[n - 3, n - 1], [n - 2, n]]),)),
             ("K3   (3 edges)", (cyc([[n - 2, n]]), cyc([[n - 2, n - 1]]))),
             ("K1,3 (3 edges)", (cyc([[n - 2, n - 1]]), cyc([[n - 3, n - 1]]))),
             ("P4   (3 edges)", (cyc([[n - 2, n - 1]]),
                                 cyc([[n - 3, n - 2], [n - 1, n]]))),
             ("C4   (4 edges)", (cyc([[n - 2, n - 1]]),
                                 cyc([[n - 3, n], [n - 2, n - 1]]),
                                 cyc([[n - 3, n - 1]])))]
    A = random_graph(n, 0.8, rng)               # dense: triangles and C4s present
    ok = True
    print(f"    host: {n} nodes, {sum(A.values()) // 2} edges")
    for name, G in cases:
        lhs = s_star_f(A, n, Sn, H, G, e)
        rhs = correlation([A], (0,) * (len(G) + 1), G, n, Sn)
        good = abs(lhs - rhs) < 1e-12 and abs(lhs) > 1e-12
        ok &= good
        tag = "ok" if good else ("FAIL" if abs(lhs - rhs) > 1e-12 else "vacuous (zero)")
        print(f"    {name:<16} (s*f)(e) = {lhs:.10f}   S^({len(G) + 1}) = {rhs:.10f}   {tag}")
    return ok


def check_argument_collapse(n, rng):
    """(a): s depends on g_1 only through the edge-rooted pattern.

    For UNDIRECTED data the seven double cosets collapse to four patterns, because the
    reversed root and the two "attach at u" / "attach at v" types coincide:
        {(), (n-1,n)}                  -> K2   (the root edge itself)
        {(n-2,n-1), (n-2,n-1,n)}       -> P3   attached at u
        {(n-2,n), (n-2,n,n-1)}         -> P3   attached at v
        {(n-3,n-1)(n-2,n)}             -> 2K2
    So N_3 = 4, not 7 -- and this must agree with the independent pattern census."""
    Sn = sym(n)
    H = subgroup_H(n, Sn)
    A = random_graph(n, 0.5, rng)
    probe = Sn[:40]
    classes = {}
    for g in Sn:
        prof = tuple(round(s_bruteforce(A, n, H, (g,), sig), 12) for sig in probe)
        classes.setdefault(prof, []).append(g)
    # the census, computed from graphs rather than from the group
    pool = [g for j in range(1, n + 1) for g in atlas_graphs(j)]
    be = census_rooted_patterns(n, 2, pool)
    census_N3 = sum(len(v) for v in be.values())
    # every double coset must fall in one of those classes
    reps_hit = set()
    for _, x in double_coset_reps(n):
        reps_hit.add(tuple(round(s_bruteforce(A, n, H, (x,), sig), 12) for sig in probe))
    ok = len(classes) == 4 and census_N3 == 4 and len(reps_hit) == 4
    print(f"    distinct s-profiles over all g_1 in S_n : {len(classes)}   (expected 4)")
    print(f"    profiles reached by the 7 double cosets : {len(reps_hit)}   (expected 4)")
    print(f"    N_3 from the independent pattern census: {census_N3}   (expected 4)   "
          f"{'ok' if ok else 'FAIL'}")
    return ok


def census_table(n):
    pool = [g for k in range(1, n + 1) for g in atlas_graphs(k)]
    by_edges = census_rooted_patterns(n, n * (n - 1) // 2, pool)
    print(f"    edge-rooted patterns with at most n = {n} vertices\n")
    print(f"    {'k':>3} {'N_k (reduced)':>15} {'C(7,k-2) (doubly red.)':>24} "
          f"{'n^(2(k-2)) (paper)':>20}")
    # N_k counts arguments of every order up to k, so the sweep must start at k = 2
    # (the one-edge pattern); starting at k = 3 would drop it and disagree with check [C].
    cum = 0
    for k in range(2, n * (n - 1) // 2 + 3):
        cum += len(by_edges.get(k - 1, []))
        if k < 3:
            continue
        dbl = math.comb(7, k - 2) if k - 2 <= 7 else 0
        print(f"    {k:>3} {cum:>15} {dbl:>24} {float((n * (n - 1)) ** (k - 2)):>20.3g}")
    return by_edges


def measure_kmax_red(n, graphs, by_edges, cap):
    print(f"\n    n={n}: {len(graphs)} non-isomorphic graphs")
    adjs = []
    for g in graphs:
        idx = {x: i for i, x in enumerate(sorted(g))}
        a = [0] * n
        for x, y in g.edges():
            a[idx[x]] |= 1 << idx[y]
            a[idx[y]] |= 1 << idx[x]
        adjs.append(a)
    sig = [() for _ in graphs]
    # k = 2 contributes the one-edge pattern (the plain edge count); starting the sweep at
    # k = 3 would omit it and make the empty graph collide with the single-edge graph.
    for k in range(2, cap + 1):
        pats = [compile_rooted(e) for e in by_edges.get(k - 1, [])]
        if pats:
            sig = [s + tuple(round(x, 9) for c in pats for x in reduced_entries(a, n, c))
                   for s, a in zip(sig, adjs)]
        coll = len(graphs) - len(set(sig))
        print(f"      reduced k-spectrum, k <= {k:>2} ({len(pats):>4} new patterns): "
              f"{coll:>5} collisions")
        if coll == 0:
            return k
    return None


def main():
    rng = random.Random(20260822)
    print("=" * 78)
    print("Verification 6: structure, completeness and cost of the REDUCED k-spectrum")
    print("=" * 78)
    ok = True

    print("\n[A] structure: s is a rooted motif density; 7 entries; group side = motif side")
    ok &= check_structure(5, rng)

    print("\n[B] completeness identity  (s*f)(identity) = S^(k-1)(G_{k-2})")
    ok &= check_completeness_identity(6, rng)

    print("\n[C] arguments collapse to edge-rooted patterns (undirected: N_3 = 4, not 7)")
    ok &= check_argument_collapse(5, rng)

    print("\n[D] number of arguments N_k")
    t = time.time()
    census_table(7)
    print(f"    ({time.time() - t:.0f}s)")

    print("\n[E] k_max^red(n): smallest k whose reduced k-spectrum separates all graphs")
    print("    (unreduced values measured previously: k_max = 4,4,4,6,6 for n = 4..8)")
    known = {5: 4, 6: 4, 7: 6}
    results = {}
    for n in (5, 6, 7):
        pool = [g for j in range(1, n + 1) for g in atlas_graphs(j)]
        be = census_rooted_patterns(n, 6, pool)
        results[n] = measure_kmax_red(n, atlas_graphs(n), be, 7)

    # Sandwich: reduced k-spectrum contains every motif with <= k-1 edges and is contained
    # in the span of motifs with <= k edges.  Writing m* = k_max - 1 for the least edge
    # count that separates, the first inclusion gives separation once k >= m*+1 = k_max,
    # the second forbids it below k = m* = k_max - 1.  So k_max^red in {k_max-1, k_max}.
    print("\n" + "=" * 78)
    print(f"{'n':>3} {'k_max^red':>11} {'k_max':>8}   predicted range")
    for n, k in sorted(results.items()):
        lo, hi = known[n] - 1, known[n]
        inside = k is not None and lo <= k <= hi
        ok &= inside
        print(f"{n:>3} {str(k):>11} {known[n]:>8}   "
              f"[{lo}, {hi}]  {'ok' if inside else 'OUTSIDE'}")
    print("=" * 78)
    print("RESULT:", "ALL CHECKS PASSED" if ok else "FAILURES PRESENT")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    raise SystemExit(main())
