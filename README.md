# Improved dimension exponent in the smoothed analysis of the simplex method

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669)  
December 28, 2026 · [Manuscript](main.pdf) · [LaTeX source](main.tex) · [Citation](CITATION.cff)

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

## Result

Consider maximizing $c^T x$ subject to $Ax\le b$ with $n\ge d\ge 2$ and a fixed unit objective. Each row of the mean matrix $(\bar A,\bar b)$ has norm at most one. All entries of the augmented matrix receive independent Gaussian noise of standard deviation $\sigma>0$.

Theorem 2 gives a randomized shadow-vertex simplex algorithm with expected pivot count

$$
O\!\left(\theta\,\sigma^{-1/2}d^{9/4}\log^{3/2}(en/d)+d^{3/2}\log^2(en)\right),
\qquad \theta = \min\{1,(d/\log(en/d))^{1/4}\}.
$$

The power of $d$ multiplying $\sigma^{-1/2}$ improves from $11/4$ in [Bach and Huiberts, FOCS 2025](https://arxiv.org/abs/2504.04197) to $9/4$ uniformly (and strictly further by the factor $\theta$ whenever $\log(en/d) > d$). For $1/\sigma\le n^K$ with fixed $K$, the sharper bound is

$$
O_K\!\left(\theta\,\sigma^{-1/2}d^{5/4}\log^{3/2}(en)+d^{3/2}\log^2(en)\right).
$$

The algorithm uses the supplied noise level. The count includes the auxiliary paths and restarts in exact real arithmetic. It does not bound bit complexity. The algorithm returns an optimal basis, an infeasibility certificate, or a feasible point and an improving recession direction.

## Reading the proof

- Sections 2–7 prove Theorem 1 for a plane spanned by one fixed objective and an independent random direction. The shadow estimate covers both unit and Gaussian right-hand sides. Independent row deletion controls small slacks. A spherical change of variables controls multipliers. The packing argument pairs changes in objective with projected displacements between retained bases.
- Sections 8–10 prove Theorem 2 for perturbed right-hand sides. The two groups in Proposition 1 allow the artificial bounds to grow without increasing the estimate. Counting all possible bases for very small noise removes the remaining logarithm of the inverse noise from the uniform bound.

The optimal dimension exponent and a comparable shadow estimate for two adversarially fixed objectives remain open.

## Reproduction

From the directory containing the paper, check the distributed files before rebuilding.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

The [verifier](verify.py) uses the Python standard library and requires assertions. Python 3.9 or later is recommended. It enumerates 56 bases and 256 subsets of one matrix, checks 126 shears, tests a subsequence of 14 vertices, and checks examples of initialization, interpolation, infeasibility and an improving ray. The basis and certificate calculations use rational arithmetic. The angular checks, 750 spherical Jacobian samples and 1,158 Gaussian density tests use floating point. These are finite consistency checks. The probability estimates and pivot bounds are proved analytically in the manuscript.

Build the paper with Tectonic.

~~~sh
tectonic main.tex
~~~

The bibliography is included in the source. A rebuilt PDF may have a different checksum. The manifest covers the citation file, this README, the distributed PDF, the LaTeX source, the verifier, and the Lean 4 companion archive.

## Lean 4 Stage-1 formalization archive (`v1.1.0`)

The archive `smoothed-simplex-d94-lean4-v110.tar.gz` accompanies this release with a Stage-1 Lean 4 formalization of the 70-theorem deterministic geometry, incidence, packing, deletion, Gaussian window, and restart algebraic core (48,039 declarations independently checked under `lake --wfail build`, `lean4checker`, and `nanoda_bin` using only standard axioms `propext`, `Classical.choice`, `Quot.sound`; the probabilistic integration and overall expected pivot bounds remain analytic in the manuscript). Full scope boundaries are documented in `LEAN_BUNDLE/SCOPE.md`.
