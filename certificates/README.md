# Exact Rational Certificates

Every file in this directory stores exact integer or rational certificate data consumed by `verify.py` using Python's standard library (`fractions`, `math.isqrt`, `json`). No floating-point solver is invoked during verification.

| File | Theorem / Proposition | Description |
|---|---|---|
| `circle.json` | Theorem 1.1 (`paper/main.tex`) | Piecewise-linear coboundary potential $V$ ($2048$ knots on the unit $\ell^1$ diamond) certifying $\gamma \in [0.28477, 0.29062]$ and $\kappa_* \in (48, 50)$ for the 1-line planar counterexample $f_{m,M}$. |
| `grid-3.json` | Section 5 (`paper/main.tex`) | Piecewise-constant potential ($4096$ cells) certifying a.s. divergence for $K=3$ discrete Chebyshev nodes at $\kappa \ge 1000$ (drift $\ge 0.003$). |
| `grid-4.json` | Section 5 (`paper/main.tex`) | Piecewise-constant potential ($4096$ cells) certifying a.s. divergence for $K=4$ discrete Chebyshev nodes at $\kappa \ge 55$ (drift $\ge 0.003$). |
| `grid-5.json` | Section 5 (`paper/main.tex`) | Piecewise-constant potential ($4096$ cells) certifying a.s. divergence for $K=5$ discrete Chebyshev nodes at $\kappa \ge 49$ (drift $\ge 0.006$). |
| `fan.json` | Proposition 3.5 (`paper/fans.tex`) | Coboundary potential certifying $\kappa_* \in (40, 41)$ for the 2-hinge (6-sector) planar cone fan. |
| `twelve.json` | Proposition 3.5 (`paper/fans.tex`) | Coboundary potential certifying $\kappa_* \in (35, 36)$ for the uniform 12-cone planar fan. |
| `moving.json` | Proposition 3.5 (`paper/fans.tex`) | Coboundary potential certifying $\gamma \in [0.343321, 0.346400]$ and $\kappa_* \in (34, 35)$ for the nonuniform 12-cone planar fan. |
| `angle-pair.json` | Proposition 3.2 (`paper/anglepair.tex`) | Two-step Bernstein box decomposition ($64$ boxes) ruling out Arcsine instability across all finite dimensions through $\kappa = 301/50$. |
| `class-value.json` | Proposition 3.3 (`paper/class-value.tex`) | Normalized-value potential certifying all-dimension Arcsine contraction on $\kappa \in [33/5, 77/10]$ across $2{,}655{,}405$ boxes. |
| `shifted-value.json` | Proposition 3.3 (`paper/class-value.tex`) | Shifted value-gradient potential certifying all-dimension Arcsine contraction through $\kappa = 8.00001$ across $164{,}789$ boxes. |
| `homogeneous-gauge.json` | Proposition 3.4 (`paper/homogeneous-gauge.tex`) | Complementary gauge potential certifying $\Gamma \le 0.690000$ and all-dimension 2-homogeneous contraction through $\kappa = 9.07$ across $133{,}353$ boxes. |
| `recursive-four-block.json` | Theorem 6.1 (`paper/recursive.tex`) | Exact rational 79-multiplier Gram certificate ($14\times 14$ matrix, 4 kernel vectors, 10 positive rational $LDL^T$ pivots) proving mass gain $r = 146/25$ and super-silver exponent $p = \log_4(146/25)$. Cross-checked against `paper/multipliers.tex` and `lean/Recursive.lean`. |
| `pep-two-step.json` | Section 6 (`paper/recursive.tex`) | Exact rational two-step separation certificate proving randomized minimax gap $\le 77/1192 < 659/10000$ (deterministic lower bound via branch-and-bound). |
