r"""
Verification 3 -- collisions.

Three questions, answered exhaustively on all graphs with 6, 7 and 8 nodes:

  (a) how many non-isomorphic graphs does the DOUBLY-REDUCED family fail to
      separate?  (families derived in verification 2: 6 motifs for the
      correlations, 19 for the spectrum)
  (b) do the UNREDUCED k-correlations up to k = C(n,2) separate them?  By the
      completeness theorem the certificate motif is G itself, so we check
      inj(G1,G1) > 0 = inj(G1,G2) directly on every colliding pair.
  (c) explicit colliding pairs, printed as graph6 strings, plus the named
      candidate pair Q3 (3-cube) vs. the Wagner graph V8.

Graphs on <= 7 nodes come from the NetworkX atlas; graphs on 8 nodes are built
by vertex augmentation of the 7-node atlas and de-duplicated up to isomorphism.
"""

import sys
from itertools import combinations, permutations

import networkx as nx
from networkx.generators.atlas import graph_atlas_g

# ---------------------------------------------------------------- motif families

PAW_EDGES = [(0, 1), (0, 2), (1, 2), (2, 3)]   # triangle {0,1,2} + pendant {2,3}
BASE = (0, 1)                                   # the always-present edge {n, n-1}


def canon_key(edges):
    """Canonical form of a small simple graph given by an edge list."""
    eset = {frozenset(e) for e in edges if e[0] != e[1]}
    verts = sorted({v for e in eset for v in e})
    best = None
    for pi in permutations(range(len(verts))):
        relab = dict(zip(verts, pi))
        key = tuple(sorted(tuple(sorted((relab[a], relab[b]))) for a, b in
                           (tuple(e) for e in eset)))
        best = key if best is None or key < best else best
    return (len(verts), best)


def doubly_reduced_families():
    """(correlation family, spectrum family) as canonical motif keys."""
    corr = {}
    for r in range(len(PAW_EDGES) + 1):
        for sub in combinations(PAW_EDGES, r):
            corr.setdefault(canon_key([BASE] + list(sub)), None)
    universe = [0, 1, 2, 3, 4, 5]               # paw vertices + 2 fresh ones
    spec = dict(corr)
    for r in range(len(PAW_EDGES) + 1):
        for sub in combinations(PAW_EDGES, r):
            for a, b in combinations(universe, 2):
                spec.setdefault(canon_key([BASE] + list(sub) + [(a, b)]), None)
    return sorted(corr), sorted(spec)


def key_to_graph(key):
    g = nx.Graph()
    g.add_nodes_from(range(key[0]))
    g.add_edges_from(key[1])
    return g


# ---------------------------------------------------------------- counting motifs

def compile_motif(H):
    """Vertex order + back-constraints for fast injective-homomorphism counting."""
    order, seen = [], set()
    for comp in nx.connected_components(H):
        root = min(comp)
        stack = [root]
        while stack:
            v = stack.pop(0)
            if v in seen:
                continue
            seen.add(v)
            order.append(v)
            stack.extend(sorted(set(H[v]) - seen))
    pos = {v: i for i, v in enumerate(order)}
    back = [[pos[u] for u in H[v] if pos[u] < pos[v]] for v in order]
    return order, back


def inj_count(compiled, adj, n):
    """Number of injective maps V(H) -> [n] carrying every H-edge to a G-edge."""
    order, back = compiled
    k = len(order)
    if k > n:
        return 0
    assign = [0] * k
    total = 0

    def rec(i, used):
        nonlocal total
        if i == k:
            total += 1
            return
        cand = ~used
        for u in back[i]:
            cand &= adj[assign[u]]
        cand &= (1 << n) - 1
        while cand:
            low = cand & -cand
            v = low.bit_length() - 1
            assign[i] = v
            rec(i + 1, used | low)
            cand ^= low

    rec(0, 0)
    return total


def adj_bits(G, n):
    idx = {v: i for i, v in enumerate(sorted(G))}
    adj = [0] * n
    for a, b in G.edges():
        adj[idx[a]] |= 1 << idx[b]
        adj[idx[b]] |= 1 << idx[a]
    return adj


def motif_vector(G, n, compiled_family):
    adj = adj_bits(G, n)
    return tuple(inj_count(c, adj, n) for c in compiled_family)


# ---------------------------------------------------------------- graph sources

def atlas_graphs(n):
    return [g for g in graph_atlas_g() if g.number_of_nodes() == n]


def augment_to(graphs, n):
    """All graphs on n nodes up to isomorphism, from all graphs on n-1 nodes."""
    buckets = {}
    out = []
    for g in graphs:
        base = nx.convert_node_labels_to_integers(g)
        for mask in range(1 << (n - 1)):
            h = base.copy()
            h.add_node(n - 1)
            for i in range(n - 1):
                if mask >> i & 1:
                    h.add_edge(i, n - 1)
            key = (h.number_of_edges(), nx.weisfeiler_lehman_graph_hash(h, iterations=3))
            bucket = buckets.setdefault(key, [])
            if not any(nx.is_isomorphic(h, o) for o in bucket):
                bucket.append(h)
                out.append(h)
    return out


# ---------------------------------------------------------------- reporting

def study(name, graphs, n, corr_c, spec_c, show=2):
    print(f"\n--- {name}: {len(graphs)} non-isomorphic graphs on {n} nodes ---")
    results = {}
    for label, fam in (("doubly-reduced correlations (6 motifs)", corr_c),
                       ("doubly-reduced spectrum      (19 motifs)", spec_c)):
        groups = {}
        for g in graphs:
            groups.setdefault(motif_vector(g, n, fam), []).append(g)
        collisions = len(graphs) - len(groups)
        colliding = [v for v in groups.values() if len(v) > 1]
        print(f"  {label}: {len(groups)} distinct vectors, "
              f"{collisions} collisions in {len(colliding)} classes")
        results[label] = colliding
        for grp in colliding[:show]:
            names = ", ".join(nx.to_graph6_bytes(g, header=False).decode().strip()
                              for g in grp[:3])
            print(f"      e.g. {{{names}}}  (|E| = {grp[0].number_of_edges()})")
    return results


def certificate_check(colliding, n):
    """For each colliding pair, verify the unreduced k-correlations separate it:
    the motif H = G1 has inj(H,G1) > 0 and inj(H,G2) = 0, with k = |E(G1)| <= C(n,2)."""
    checked = failed = 0
    worst_k = 0
    for grp in colliding:
        for g1, g2 in combinations(grp, 2):
            H = nx.convert_node_labels_to_integers(g1)
            H.remove_nodes_from([v for v in list(H) if H.degree(v) == 0])
            if H.number_of_nodes() == 0:
                continue
            H = nx.convert_node_labels_to_integers(H)
            c = compile_motif(H)
            a = inj_count(c, adj_bits(g1, n), n)
            b = inj_count(c, adj_bits(g2, n), n)
            checked += 1
            worst_k = max(worst_k, g1.number_of_edges())
            if not (a > 0 and b == 0):
                failed += 1
                print(f"      FAIL certificate on pair with inj={a},{b}")
    return checked, failed, worst_k


def main():
    corr_keys, spec_keys = doubly_reduced_families()
    corr_c = [compile_motif(key_to_graph(k)) for k in corr_keys]
    spec_c = [compile_motif(key_to_graph(k)) for k in spec_keys]

    print("=" * 74)
    print("Verification 3: collisions of the doubly-reduced family vs. completeness")
    print("=" * 74)
    print(f"\nmotif families (from verification 2): "
          f"{len(corr_keys)} correlation motifs, {len(spec_keys)} spectrum motifs")

    ok = True
    all_colliding = []
    for n in (6, 7):
        graphs = atlas_graphs(n)
        res = study(f"atlas n={n}", graphs, n, corr_c, spec_c)
        all_colliding.append((n, res))

    print("\nbuilding all graphs on 8 nodes by augmentation (this takes a minute)...")
    g8 = augment_to(atlas_graphs(7), 8)
    print(f"  built {len(g8)} graphs on 8 nodes up to isomorphism (expected 12346)")
    ok &= (len(g8) == 12346)
    res8 = study("all n=8", g8, 8, corr_c, spec_c)
    all_colliding.append((8, res8))

    chordal = [g for g in g8 if nx.is_connected(g) and nx.is_chordal(g)]
    res8c = study("connected chordal n=8", chordal, 8, corr_c, spec_c)

    print("\n--- named pair: Q3 (3-cube) vs. Wagner graph V8 ---")
    q3 = nx.convert_node_labels_to_integers(nx.hypercube_graph(3))
    v8 = nx.circulant_graph(8, [1, 4])
    print(f"  isomorphic? {nx.is_isomorphic(q3, v8)}   "
          f"(3-regular, triangle-free, 8 nodes, both)")
    for label, fam in (("correlations", corr_c), ("spectrum", spec_c)):
        a, b = motif_vector(q3, 8, fam), motif_vector(v8, 8, fam)
        print(f"  doubly-reduced {label:<13}: {'COLLIDE' if a == b else 'separated'}")

    print("\n--- do the unreduced k-correlations separate every colliding pair? ---")
    for n, res in all_colliding:
        for label, colliding in res.items():
            if not colliding:
                continue
            checked, failed, wk = certificate_check(colliding, n)
            ok &= (failed == 0)
            print(f"  {'ok ' if failed == 0 else 'FAIL'} n={n} {label}: "
                  f"{checked - failed}/{checked} pairs separated by the motif H = G1, "
                  f"largest k used = {wk} (bound C(n,2) = {n*(n-1)//2})")

    print("\n" + "=" * 74)
    print("RESULT:", "ALL CHECKS PASSED" if ok else "FAILURES PRESENT")
    print("=" * 74)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    raise SystemExit(main())
