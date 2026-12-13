# AI-Science

Work-in-progress drafts of theory papers in quantum computing and algebraic graph theory: partial, unverified
results that might interest someone.

> [!WARNING]
> Everything here is a **draft**. The papers were **written with AI assistance and the results have not been
> fully checked**. Nothing has been peer-reviewed, so proofs may contain gaps or errors and statements may change.
> If you find a mistake, please [open an issue](../../issues).

## Contents at a glance

| Paper | Folder | Tags |
|---|---|---|
| [Fidelity of Feed-Forward GHZ State Preparation under Gate Noise](#fidelity-of-feed-forward-ghz-state-preparation-under-gate-noise) | [`GHZ-Noise/`](GHZ-Noise/) | `quantum` `noise-analysis` `state-preparation` `GHZ` `feed-forward` `has-code` |
| [Noise Resilience of Grover-Rudolph State Preparation with Bucket-Brigade QRAM](#noise-resilience-of-grover-rudolph-state-preparation-with-bucket-brigade-qram) | [`NoiseResilience-StatePrepKP/`](NoiseResilience-StatePrepKP/) | `quantum` `noise-analysis` `state-preparation` `QRAM` |
| [Completeness of k-correlations](#completeness-of-k-correlations) | [`MOSS-Completeness/`](MOSS-Completeness/) | `graph-isomorphism` `skew-spectrum` `representation-theory` `invariant-theory` `has-code` |
| [Other observations on k-correlations](#other-observations-on-k-correlations) | [`MOSS-Completeness/`](MOSS-Completeness/) | `graph-isomorphism` `skew-spectrum` `invariant-theory` `lower-bounds` `has-code` |
| [Completeness and cost of the reduced k-spectrum](#completeness-and-cost-of-the-reduced-k-spectrum) | [`MOSS-Completeness/`](MOSS-Completeness/) | `graph-isomorphism` `skew-spectrum` `representation-theory` `has-code` |
| [How far apart are the k-correlations of non-isomorphic graphs?](#how-far-apart-are-the-k-correlations-of-non-isomorphic-graphs) | [`MOSS-Completeness/`](MOSS-Completeness/) | `graph-isomorphism` `skew-spectrum` `quantum` `lower-bounds` |

## Browse by tag

| Tag | Meaning | Papers |
|---|---|---|
| `quantum` | quantum algorithms and circuits | [GHZ noise](#fidelity-of-feed-forward-ghz-state-preparation-under-gate-noise), [Grover-Rudolph + QRAM](#noise-resilience-of-grover-rudolph-state-preparation-with-bucket-brigade-qram), [Distance](#how-far-apart-are-the-k-correlations-of-non-isomorphic-graphs) |
| `noise-analysis` | fidelity bounds under gate or memory noise | [GHZ noise](#fidelity-of-feed-forward-ghz-state-preparation-under-gate-noise), [Grover-Rudolph + QRAM](#noise-resilience-of-grover-rudolph-state-preparation-with-bucket-brigade-qram) |
| `state-preparation` | preparing a target quantum state | [GHZ noise](#fidelity-of-feed-forward-ghz-state-preparation-under-gate-noise), [Grover-Rudolph + QRAM](#noise-resilience-of-grover-rudolph-state-preparation-with-bucket-brigade-qram) |
| `GHZ` | Greenberger-Horne-Zeilinger states | [GHZ noise](#fidelity-of-feed-forward-ghz-state-preparation-under-gate-noise) |
| `feed-forward` | mid-circuit measurement and classical control | [GHZ noise](#fidelity-of-feed-forward-ghz-state-preparation-under-gate-noise) |
| `QRAM` | quantum random access memory | [Grover-Rudolph + QRAM](#noise-resilience-of-grover-rudolph-state-preparation-with-bucket-brigade-qram) |
| `graph-isomorphism` | invariants that tell graphs apart | [Completeness](#completeness-of-k-correlations), [Other observations](#other-observations-on-k-correlations), [Reduced spectrum](#completeness-and-cost-of-the-reduced-k-spectrum), [Distance](#how-far-apart-are-the-k-correlations-of-non-isomorphic-graphs) |
| `skew-spectrum` | the Generalized Skew Spectrum and its k-correlations | [Completeness](#completeness-of-k-correlations), [Other observations](#other-observations-on-k-correlations), [Reduced spectrum](#completeness-and-cost-of-the-reduced-k-spectrum), [Distance](#how-far-apart-are-the-k-correlations-of-non-isomorphic-graphs) |
| `representation-theory` | Fourier analysis on the symmetric group | [Completeness](#completeness-of-k-correlations), [Reduced spectrum](#completeness-and-cost-of-the-reduced-k-spectrum) |
| `invariant-theory` | invariant polynomials and separating degree | [Completeness](#completeness-of-k-correlations), [Other observations](#other-observations-on-k-correlations) |
| `lower-bounds` | impossibility results, barriers, tightness | [Other observations](#other-observations-on-k-correlations), [Distance](#how-far-apart-are-the-k-correlations-of-non-isomorphic-graphs) |
| `has-code` | comes with scripts that check the claims numerically | [GHZ noise](#fidelity-of-feed-forward-ghz-state-preparation-under-gate-noise), [Completeness](#completeness-of-k-correlations), [Other observations](#other-observations-on-k-correlations), [Reduced spectrum](#completeness-and-cost-of-the-reduced-k-spectrum) |

---

## Quantum noise and state preparation

### Fidelity of Feed-Forward GHZ State Preparation under Gate Noise

📄 [`GHZ-Noise/main.tex`](GHZ-Noise/main.tex) · 🧪 [`GHZ-Noise/check_ghz_noise.py`](GHZ-Noise/check_ghz_noise.py)
<br>`quantum` `noise-analysis` `state-preparation` `GHZ` `feed-forward` `has-code`

The $n$-qubit GHZ state can be prepared in constant depth from $n-1$ Bell pairs. One CNOT per pair fuses
the pairs into a chain, the fused qubits are measured, and the prefix parities of the outcomes decide a
Pauli correction on each output qubit. This paper asks what happens when **every gate is noisy**: each
one-qubit gate is within diamond distance $\varepsilon$ of the ideal one, and each two-qubit gate is within
$\varepsilon_2$. It proves

$$
1 - F \le (2n-1)\varepsilon + (2n-2)\varepsilon_2 =: \Sigma ,
$$

and shows the bound is tight to first order: an explicit dephasing instance gives
$\Sigma - \Sigma^2 \le 1-F \le \Sigma$. Under uniform depolarizing noise the first-order infidelity is
$\frac{5n-3}{3}\varepsilon + \frac{26n-28}{15}\varepsilon_2$.

**Takeaway:** feed-forward does not amplify gate noise. A single fault can flip the corrections on a whole
suffix of the register, yet the infidelity is governed by the *number* of noisy locations, not by the weight
of the propagated errors.

The script `check_ghz_noise.py` simulates the protocol exactly with density matrices for $n = 2, \dots, 5$
and checks every claim numerically. It needs only NumPy.

### Noise Resilience of Grover-Rudolph State Preparation with Bucket-Brigade QRAM

📄 [`NoiseResilience-StatePrepKP/main.tex`](NoiseResilience-StatePrepKP/main.tex)
<br>`quantum` `noise-analysis` `state-preparation` `QRAM`

The Grover-Rudolph algorithm prepares $|\psi_p\rangle = \sum_z \sqrt{p_z}\,|z\rangle$ through $n$ levels of
prefix-controlled rotations. When $p$ is classical data, the rotation angles are loaded with QRAM. Hann,
Lee, Girvin and Jiang proved that a single bucket-brigade QRAM query is robust to noise. Grover-Rudolph,
however, makes $2(n-1)$ queries, each addressed by qubits that earlier noisy rounds produced. Per-query
infidelity bounds do not compose linearly in general: coherent errors can add up quadratically.

The paper isolates an abstract property, the **$\varepsilon$-faithful query**, and proves for $m$-bit angles

$$
1 - \langle\tilde\psi|\rho|\tilde\psi\rangle \le 8(n-1)m\varepsilon
\qquad\text{and}\qquad
1 - \langle\psi_p|\rho|\psi_p\rangle \le \frac{\pi^2}{4}\, n\, 4^{-m} + 8(n-1)m\varepsilon ,
$$

where $|\tilde\psi\rangle$ is the noiseless output computed with the rounded angles. The first bound covers
QRAM noise alone; the second adds the rounding error. The key step turns faithfulness into an $O(\varepsilon)$
bound in diamond distance. The bound is tight up to a constant in the abstract model. For bucket-brigade QRAM
with router error probability $\gamma$ per time step, the noise contribution is $O(m\gamma n^3)$.
A side result sharpens the angle-stability bound of Falcó, Falcó-Pomares and Matthies from
$\mathrm{TV} \le n\eta$ to $\mathrm{TV} \le \sqrt{n}\,\eta$.

---

## k-correlations and the Generalized Skew Spectrum

All four notes live in [`MOSS-Completeness/`](MOSS-Completeness/). They study the $k$-correlations and
$k$-spectra of the **Generalized Skew Spectrum**
([Bellante, Plávala, Luongo, arXiv:2505.23609](https://arxiv.org/abs/2505.23609)). This is a family of
graph-isomorphism invariants built from Fourier analysis on the symmetric group $S_n$, and it extends the skew
spectrum of Kondor and Borgwardt. That paper conjectured that the $k$-correlations with $k < k_{\max} = O(n^2)$
form a complete invariant. All four notes rest on one observation: **a $k$-correlation is an injective
homomorphism count of a $k$-edge motif.**

Suggested reading order: *Completeness* → *Other observations* → *Reduced spectrum* → *Distance*.

### Completeness of k-correlations

📄 [`MOSS-Completeness/kcorr_completeness.tex`](MOSS-Completeness/kcorr_completeness.tex)
<br>`graph-isomorphism` `skew-spectrum` `representation-theory` `invariant-theory` `has-code`

This note proves the conjecture for undirected, unweighted graphs, with
$k_{\max} \le \min\lbrace e, \binom{n}{2} - e\rbrace + 1$, where $e$ is the number of edges, and in particular
$k_{\max} \le \binom{n}{2} + 1$. The same holds for
multi-orbit data that takes values in a finite set. Read as polynomials in the entries of the adjacency matrix,
the $k$-correlations are exactly the $S_n$-invariant polynomials, degree by degree. Completeness therefore
becomes the classical invariant-theory question of the *separating degree*. Appendices cover cosets, double
cosets and the representation theory used.

### Other observations on k-correlations

📄 [`MOSS-Completeness/other_observations.tex`](MOSS-Completeness/other_observations.tex)
<br>`graph-isomorphism` `skew-spectrum` `invariant-theory` `lower-bounds` `has-code`

This companion note collects what the completeness argument does *not* settle:
1. **Weighted data.** For arbitrary complex-valued data, the separating degree is $O(n^2 r)$, where $r$ is
   the number of distinct values. That gives $O(n^4)$ unconditionally; the $O(n^2)$ form remains open.
2. **Lower bound.** No bound better than $(\frac12 - o(1))\,n$ is possible. Exhaustive computation for
   $n \le 8$ puts the truth near $\frac34 n$, so the conjecture is sharpened to $k_{\max} = \Theta(n)$.
3. **The doubly-reduced spectrum is incomplete.** It sees only a bounded family of motifs on at most six
   vertices, a family that does not grow with $n$. Explicit colliding pairs already appear at $n = 8$.
4. **Weisfeiler-Leman.** The relationship with the Weisfeiler-Leman hierarchy is made exact.

### Completeness and cost of the reduced k-spectrum

📄 [`MOSS-Completeness/reduced.tex`](MOSS-Completeness/reduced.tex)
<br>`graph-isomorphism` `skew-spectrum` `representation-theory` `has-code`

The Generalized Skew Spectrum comes in three forms: unreduced, reduced and doubly-reduced. This note shows that
**the reduction is free**. The reduced $k$-spectrum contains every motif count with at most $k-1$ edges,
exactly, so it is complete at the same order as the unreduced one; the least sufficient $k$ differs by at most
one. All of the lost expressivity comes from the *double* reduction. What the reduction buys is cost: the
Fourier transform drops from $S_n$ to $S_n/S_{n-2}$, and each argument reports at most seven scalars instead
of $n(n-1)$.

### How far apart are the k-correlations of non-isomorphic graphs?

📄 [`MOSS-Completeness/distance.tex`](MOSS-Completeness/distance.tex)
<br>`graph-isomorphism` `skew-spectrum` `quantum` `lower-bounds`

Non-isomorphic graphs have different $k$-correlation vectors, but *how* different? For a quantum algorithm
that receives copies of a state built from the vector, a $1/\mathrm{poly}(n)$ gap means polynomially many
copies suffice. The answer has three regimes, governed by $m^\ast$, the size of the smallest motif that
distinguishes the two graphs:
- The gap is always at least $1/(n)_{m^\ast}$, where $(n)_m$ is the falling factorial. That is
  $1/\mathrm{poly}(n)$ exactly when $m^\ast = O(1)$, which holds for all but an $O(1/n)$ fraction of
  random pairs.
- Since $m^\ast \le n$, the gap is never below $1/n!$.
- There are adversarial pairs on which every $k$-correlation with $k \le \alpha n/2$ agrees exactly. On those
  pairs the gap is zero, so a uniform $1/\mathrm{poly}(n)$ guarantee is false.

### Verification scripts

[`MOSS-Completeness/verification/`](MOSS-Completeness/verification/) contains brute-force checks of the
combinatorial claims. Each script recomputes its result from the definitions rather than from the theorems.
Details and expected outputs are in its [README](MOSS-Completeness/verification/README.md).

| Script | Backs |
|---|---|
| `motif_identity.py` | Completeness: the motif dictionary (the load-bearing lemma) |
| `kmax_empirical.py` | Completeness: measures $k_{\max}(n)$ exhaustively for $n = 4, \dots, 8$ |
| `collisions.py` | Completeness and Other observations: incompleteness of the doubly-reduced family, and the completeness certificate |
| `double_coset_motifs.py` | Other observations: the motifs the doubly-reduced spectrum can see |
| `weighted_separating_degree.py` | Other observations: separating degree for weighted graphs |
| `reduced_spectrum.py` | Reduced spectrum: structure, completeness and cost of the reduced $k$-spectrum |

---

## Building and running

Each `.tex` file is self-contained: it has an inline bibliography and needs no external files beyond a
standard TeX Live install.

```sh
cd GHZ-Noise && latexmk -pdf main.tex                  # or: pdflatex main.tex (run twice)
cd MOSS-Completeness && latexmk -pdf kcorr_completeness.tex
```

Numerical checks:

```sh
cd GHZ-Noise && python3 check_ghz_noise.py             # requires numpy
cd MOSS-Completeness/verification && python3 motif_identity.py   # requires numpy, scipy, networkx
```

`collisions.py` (about a minute) and `kmax_empirical.py` (a few minutes) enumerate all graphs on 8 nodes; the
other scripts finish in seconds.

## Repository layout

```
.
├── GHZ-Noise/
│   ├── main.tex                    # Fidelity of feed-forward GHZ state preparation under gate noise
│   └── check_ghz_noise.py          # numerical checks (NumPy)
├── NoiseResilience-StatePrepKP/
│   └── main.tex                    # Noise resilience of Grover-Rudolph with bucket-brigade QRAM
└── MOSS-Completeness/
    ├── kcorr_completeness.tex      # Completeness of k-correlations
    ├── other_observations.tex      # Other observations on k-correlations
    ├── reduced.tex                 # Completeness and cost of the reduced k-spectrum
    ├── distance.tex                # How far apart are the k-correlations of non-isomorphic graphs?
    └── verification/               # brute-force checks (NumPy, SciPy, NetworkX)
```

## Feedback

Corrections, counterexamples and questions are welcome. Please [open an issue](../../issues).

## License

All content in this repository, text and code alike, is licensed under
[Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
See [`LICENSE`](LICENSE).
