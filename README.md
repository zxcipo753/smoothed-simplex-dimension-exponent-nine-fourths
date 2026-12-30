# Improved dimension exponent in the smoothed analysis of the simplex method

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669)  
First released December 28, 2026 · [Current manuscript source](main.tex) · [Citation](CITATION.cff)

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

**Edition note.** The [distributed PDF](main.pdf) is the earlier [archived paper](https://doi.org/10.5281/zenodo.25699297). It predates the changes in the current source. The archived paper includes the large-row factor $\theta$. The source revision of December 30, 2026 removes the need to supply the noise level, extends the pivot guarantee to unit right-hand sides, sharpens the additive term, and adds Theorems 3 and 4. Use the source for those results.

## Expected pivots and shadow size

Maximize $c^T x$ subject to $Ax\le b$, with $n\ge d\ge 2$ and a fixed unit objective. Either $b$ is the all-ones vector and the rows of $A$ are perturbed, or the augmented rows of $(A,b)$ are perturbed. In each case the perturbed rows are independent Gaussians with means of norm at most one and covariance $\sigma^2 I$, for any $\sigma>0$.

Put $L=\log(en/d)$, $J=\log(en)$, $D=\min\{dL,\log(en/\min(1,\sigma))\}$ and $\theta=\min\{1,(d/L)^{1/4}\}$. The randomized shadow-vertex algorithm of Theorem 2 uses

$$
O\!\left(\theta\,\sigma^{-1/2}d^{5/4}\sqrt L\,D + d^{3/2}\sqrt L\,J\right)
$$

expected pivots, including initialization and all restarts. Using $D\le dL$ gives dimension exponent $9/4$ in the noise-dependent term, compared with $11/4$ in [Bach and Huiberts](https://arxiv.org/abs/2504.04197v2). If $1/\sigma\le n^K$ for fixed $K$, then $D=O_K(J)$.

The algorithm receives only $A,b,c$. It returns an optimal basis, an infeasibility certificate, or a feasible point and an improving recession direction. Section 10 counts the local work in exact real arithmetic with standard Gaussian and uniform draws and square roots. There is no bit complexity claim.

Theorem 1 gives the same upper bound for feasible bases hit by the plane spanned by $c$ and an independent uniform direction. The higher-dimensional argument requires this randomness. Sections 2–7 charge small slacks by deleting rows, move the random direction to control multipliers, and bound the number of surviving bases by pairing changes in objective with projected displacements. Sections 8–10 construct the starting simplex and average over the random scale before counting the paths.

## Lower bounds and the planar case

- Theorem 3 constructs repeated mean rows in both models. It applies for $n\ge C_0^d$ with an absolute constant $C_0>1$, $0<\sigma\le1$ and $\sigma\sqrt{\log n}$ sufficiently small. In the special case $n\ge\lfloor(4/\sigma)^d\rfloor$, the expected graph diameter, expected hit count and expected length of this algorithm's last path are each $\Omega(\sqrt{d/\sigma}\,\log^{1/4} n)$. At equality in the row threshold and $0<\sigma\le1/d$, this yields $\Omega(\sigma^{-1/2}d^{3/4}\log^{1/4}(4/\sigma))$ for all sufficiently large $d$. The upper and lower bounds in high dimensions leave a gap.
- Theorem 4 determines the worst expected number of vertices for $d=2$, $n\ge3$ and unit right-hand sides. The same order holds for the worst expected edge count of the convex hull of the rows. Both are $\Theta(\min\{n,\sqrt{\log n}+\sigma^{-1/2}\log^{1/4}(e+n\sqrt\sigma)\})$.

## Checking the files

Run these commands from the manuscript directory before rebuilding the paper.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

The [verifier](verify.py) uses the Python standard library and requires assertions. Python 3.9 or later is recommended. It checks small systems using rational arithmetic and tests numerical identities for the spherical change of variables, Gaussian estimates, starting covariance, repeated constraints and planar hulls. The finite checks cannot establish the asymptotic bounds.

The bibliography is included in the source. To typeset a new PDF, run `tectonic main.tex` in a copy. This replaces the earlier PDF and changes its checksum.

## Lean 4 companion

The [Stage-1 archive](smoothed-simplex-d94-lean4-v110.tar.gz) retains the proof sources, export and verification logs of the earlier core. The archive name identifies that core. Its scope notes and manuscript checksum refer to the current source. The 70 theorem statements include deterministic geometry, deletion, Gaussian interval estimates, packing, certificate identities and conditional restart algebra. The historical checker logs cover the dependency closure of these statements. The randomized algorithm, the full probability estimates and all four numbered theorems remain analytic. See `LEAN_BUNDLE/SCOPE.md` for the exact boundaries.
