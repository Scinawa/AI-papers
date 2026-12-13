# AI-Science

Work-in-progress drafts in quantum computing and algebraic graph theory.

> [!WARNING]
> These drafts were written with AI assistance and the results have not been fully checked or peer-reviewed.
> Found a mistake? [Open an issue](../../issues).

## Contents

- [Fidelity of Feed-Forward GHZ State Preparation under Gate Noise](#fidelity-of-feed-forward-ghz-state-preparation-under-gate-noise) · `quantum` `noise-analysis` `state-preparation` `GHZ` `feed-forward` `has-code`
- [Noise Resilience of Grover-Rudolph State Preparation with Bucket-Brigade QRAM](#noise-resilience-of-grover-rudolph-state-preparation-with-bucket-brigade-qram) · `quantum` `noise-analysis` `state-preparation` `QRAM`
- [k-correlations and the Generalized Skew Spectrum](#k-correlations-and-the-generalized-skew-spectrum) · `graph-isomorphism` `skew-spectrum`
  - [Completeness of k-correlations](#completeness-of-k-correlations) · `representation-theory` `invariant-theory` `has-code`
  - [Other observations on k-correlations](#other-observations-on-k-correlations) · `invariant-theory` `lower-bounds` `has-code`
  - [Completeness and cost of the reduced k-spectrum](#completeness-and-cost-of-the-reduced-k-spectrum) · `representation-theory` `has-code`
  - [How far apart are the k-correlations of non-isomorphic graphs?](#how-far-apart-are-the-k-correlations-of-non-isomorphic-graphs) · `quantum` `lower-bounds`

## Fidelity of Feed-Forward GHZ State Preparation under Gate Noise

[`GHZ-Noise/main.tex`](GHZ-Noise/main.tex) · numerical checks: [`check_ghz_noise.py`](GHZ-Noise/check_ghz_noise.py)

Constant-depth GHZ preparation from Bell pairs, measurements and feed-forward, with every gate noisy
($\varepsilon$ / $\varepsilon_2$ in diamond distance for one- / two-qubit gates):

$$
1 - F \le (2n-1)\varepsilon + (2n-2)\varepsilon_2 =: \Sigma ,
$$

tight to first order ($1-F \ge \Sigma - \Sigma^2$ under dephasing). Under depolarizing noise,
$1-F \approx \frac{5n-3}{3}\varepsilon + \frac{26n-28}{15}\varepsilon_2$.

## Noise Resilience of Grover-Rudolph State Preparation with Bucket-Brigade QRAM

[`NoiseResilience-StatePrepKP/main.tex`](NoiseResilience-StatePrepKP/main.tex)

Grover-Rudolph state preparation with $m$-bit angles loaded from $\varepsilon$-faithful QRAM
($\tilde\psi$: noiseless output with rounded angles):

$$
1 - \langle\tilde\psi|\rho|\tilde\psi\rangle \le 8(n-1)m\varepsilon ,
\qquad
1 - \langle\psi_p|\rho|\psi_p\rangle \le \frac{\pi^2}{4}\, n\, 4^{-m} + 8(n-1)m\varepsilon .
$$

Bucket-brigade QRAM gives $O(m\gamma n^3)$. Also sharpens the angle-stability bound from $n\eta$ to $\sqrt{n}\,\eta$.

## k-correlations and the Generalized Skew Spectrum

Notes in [`MOSS-Completeness/`](MOSS-Completeness/) following up on
[arXiv:2505.23609](https://arxiv.org/abs/2505.23609). Brute-force checks are in
[`verification/`](MOSS-Completeness/verification/).

### Completeness of k-correlations

[`kcorr_completeness.tex`](MOSS-Completeness/kcorr_completeness.tex): proves the completeness conjecture for
unweighted graphs ($e$ edges) and finite-alphabet data:

$$
k_{\max} \le \min\lbrace e, \tbinom{n}{2} - e \rbrace + 1 .
$$

### Other observations on k-correlations

[`other_observations.tex`](MOSS-Completeness/other_observations.tex): separating degree $O(n^2 r)$ for
weighted data ($r$ distinct values); lower bound $(\frac12 - o(1))\,n$, with numerics suggesting
$k_{\max} = \Theta(n)$; the doubly-reduced spectrum is incomplete.

### Completeness and cost of the reduced k-spectrum

[`reduced.tex`](MOSS-Completeness/reduced.tex): the reduced $k$-spectrum is complete at the same order (the
least $k$ shifts by at most one), with a Fourier transform over $S_n/S_{n-2}$ instead of $S_n$.

### How far apart are the k-correlations of non-isomorphic graphs?

[`distance.tex`](MOSS-Completeness/distance.tex): the separation is at least $1/(n)_{m^\ast}$, where
$m^\ast$ is the size of the smallest distinguishing motif. That is $1/\mathrm{poly}(n)$ for almost all
pairs, but some pairs agree on every $k \le \alpha n/2$.

## Building

Each `.tex` file is self-contained: `latexmk -pdf main.tex`.

## License

[CC BY 4.0](LICENSE)
