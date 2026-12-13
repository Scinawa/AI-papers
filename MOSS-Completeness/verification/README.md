# Verification for the notes

Brute-force checks of every combinatorial claim in `../kcorr_completeness.tex`,
`../other_observations.tex` and `../reduced.tex`. Each script re-derives its result from
the definitions rather than reusing the theory, so a failure means a theorem is wrong, not that
a script is out of date.

Statements are referenced by name, not by number, so that these rows survive renumbering of the
notes.

Requires `numpy`, `scipy`, `networkx`. Run from this directory.

| script | note | checks | expected |
|---|---|---|---|
| `motif_identity.py` | `kcorr_completeness` | Lemma *Motif dictionary*: a $k$-correlation equals $(n-m)!/n!\cdot\mathrm{inj}(H,A)$ | all 96 configurations match ($n\le6$, $k\le4$, $d\le2$, 0/1 and weighted, directed and undirected); plus left-translation invariance and the paper's element-ordering / element-distinctness theorems |
| `double_coset_motifs.py` | `other_observations` | Proposition *The paw*: the 7 double-coset reps span the **paw** graph | 7 double cosets at $n=5,6$; 4 undirected edges on $\{n,n{-}1,n{-}2,n{-}3\}$; 6 correlation motifs, 19 spectrum motifs |
| `collisions.py` | `other_observations, kcorr_completeness` | Proposition *Bounded family, hence incomplete*: the doubly-reduced family is incomplete; and the certificate of Theorem *Completeness of k-correlations* works | collisions 0 / 65 / 3218 (6 motifs) and 0 / 0 / 20 (19 motifs) at $n=6,7,8$; all 5108 colliding pairs separated by $H=G_1$ with $k\le22\le\binom82$ |
| `kmax_empirical.py` | `kcorr_completeness` | Open problem *Is $k_{\max}(n)=\Theta(n)$?*: measures $k_{\max}(n)$ exhaustively | $k_{\max}=4,4,4,6,6$ for $n=4,\dots,8$ |
| `reduced_spectrum.py` | `reduced` | Structure, completeness and cost of the **reduced** (not doubly-reduced) $k$-spectrum | $s$ = rooted motif density; $(s\star f)$ bi-$H$-invariant; $(s\star f)(e)=\mathcal S^{(k-1)}$; $N_3=4$; $k_{\max}^{\rm red}=3,4,5$ for $n=5,6,7$ |
| `weighted_separating_degree.py` | `other_observations` | Open problem *Is $\beta_{\mathrm{sep}}\in O(n^2)$?*: separating degree for weighted graphs | $\beta_{\mathrm{sep}}=3,4,4$ at $n=3,4,5$; no counterexample to the $O(n^2)$ form. Add `--deep` for $n=5$ |

The weighted search is stochastic. It repeats the descent from several independent reference
points $\varphi_1$ per degree, because whether a degree-$D$ collision exists depends on
$\varphi_1$; with a single reference point the $n=4$, $D=3$ collision is missed about half the
time. Verified reproducible across seeds 1, 2, 3.

Runtimes: everything except `collisions.py`, `kmax_empirical.py` and `reduced_spectrum.py`
finishes in seconds; those three build all 12346 graphs on 8 nodes and take a few minutes each.

Three caveats on how to read the output.

* In `collisions.py` the 19-motif family is an **over-approximation** of the doubly-reduced
  spectrum (the $\tau$ projection is lossy, so the real object sees no more than this). A
  *collision* of the 19-motif family is therefore a genuine collision of the doubly-reduced
  spectrum; a *separation* is not a proof of completeness.
* In `weighted_separating_degree.py`, a rank-deficient Jacobian is a proof that the degree is
  too small. "No off-orbit point found" is only evidence, since the search is local.

* In `reduced_spectrum.py`, the sweeps over $k$ start at $k=2$ so that the one-edge
  pattern (the plain edge count) is included. Starting at $k=3$ omits it and makes the
  empty graph collide with the single-edge graph — a spurious collision that never clears.
