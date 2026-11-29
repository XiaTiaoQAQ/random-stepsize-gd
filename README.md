# Arcsine Instability and Super-Silver Acceleration for Random-Stepsize Gradient Descent

[![Verification](https://github.com/XiaTiaoQAQ/random-stepsize-gd/actions/workflows/verify.yml/badge.svg)](https://github.com/XiaTiaoQAQ/random-stepsize-gd/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24653003.svg)](https://doi.org/10.5281/zenodo.24653003)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**English** | [简体中文](README.zh-CN.md)

**Author:** YiFan Wang (`wangyifan@404.fan`)  
**Manuscript:** [`paper/main.pdf`](paper/main.pdf)  
**Archival DOI (`v1.0.0`):** [10.5281/zenodo.24653003](https://doi.org/10.5281/zenodo.24653003) (Concept DOI, all versions: [10.5281/zenodo.24653002](https://doi.org/10.5281/zenodo.24653002))  
**Verification:** Zero-dependency exact rational Python verifier (`verify.py`) + Lean 4.14.0 zero-axiom kernel audit (`lean/`)

---

## Overview

In *Acceleration by random stepsizes: hedging, equalization, and the Arcsine stepsize schedule* (*Foundations of Computational Mathematics*, [arXiv:2412.05790v2](https://arxiv.org/abs/2412.05790v2)), Altschuler and Parrilo showed that gradient descent with i.i.d. Arcsine inverse stepsizes achieves the optimal $O(\sqrt{\kappa}\log(1/\epsilon))$ rate on orthogonally separable smooth strongly convex objectives, and posed two open questions in Section 6:

1. **Does Arcsine stepsize acceleration extend to general (nonseparable) smooth strongly convex functions?**
2. **If not, can any other randomized stepsize schedule beat the deterministic silver rate $\log_2(1+\sqrt{2})$ on general smooth convex functions?**

This repository contains the flagship manuscript, exact rational certificates, zero-dependency Python verifier, and Lean 4.14.0 formalization resolving both questions directly.

---

## Main Results

### 1. Explicit Planar Divergence of Arcsine GD and Global Stability Bracket

On the one-line nonseparable objective $f_{m,M}\in\mathcal{F}_{m,M}(\mathbb{R}^2)$ with $c=(M+m)/2$, $h=(M-m)/2$, $(a,b,d)=(13/25, 3/5, 1/4)$,

$$f_{m,M}(x,y) = \frac{c}{2}(x^2 + y^2) + \frac{h}{2}\!\left(\frac{13}{25}x|x| + \frac{6}{5}xy + \frac{1}{4}y|y|\right),$$

i.i.d. Arcsine inverse-stepsize gradient descent satisfies $\lim_{n\to\infty}\frac{1}{n}\log(\|z_n\|/\|z_0\|) = \log q(\kappa) + \gamma$ almost surely (and $R_n \to q e^\gamma$ in $L^1$) for every nonoptimal start $z_0 \neq 0$, where $\gamma \in [0.28477, 0.29062]$ is independent of $(m,M)$ and $q(\kappa) = (\sqrt{\kappa}-1)/(\sqrt{\kappa}+1)$. Thus $f_{m,M}$ diverges exponentially almost surely for every $\kappa \ge 50$ (exact threshold $\kappa_* \in (48,50)$). Because dimension $d=1$ is separable, $d=2$ is the minimal counterexample dimension.

- **Real-analytic smoothing:** Replacing $x|x|/2, y|y|/2$ by $J_e(t)=\int_0^t(\sqrt{s^2+e^2}-e)\,ds$ gives a globally real-analytic $F_e \in \mathcal{F}_{m,M}(\mathbb{R}^2)$ whose escape probability tends to $1$ as $\|z_0\|\to\infty$ for $\kappa\ge 50$.
- **Discrete Chebyshev-node laws:** Uniform i.i.d. sampling on $K=3,4,5$ Chebyshev nodes converges on every quadratic, yet diverges almost surely on $f_{m,M}$ for $\kappa \ge 1000, 55, 49$, respectively.
- **Tightened planar cone fans:** Piecewise-quadratic 2-hinge, uniform 12-cone, and nonuniform 12-cone fans push the certified Arcsine divergence threshold down to every $\kappa \ge 35$ ($\kappa_* \in (34, 35)$).
- **All-dimension universal contraction:** Uniform two-step angle-pair and normalized-value conditional drift certificates prove almost-sure exponential contraction for **every** $f\in\mathcal{F}_{m,M}(\mathbb{R}^d)$ across all finite dimensions through $\kappa = 8.00001$ (and through $\kappa = 9.07$ for positively 2-homogeneous objectives via a complementary convex gauge), bracketing the global instability threshold within:

$$8.00001 \;\le\; \kappa_{\inf} \;<\; 35 \qquad\text{and}\qquad 9.07 \;<\; \kappa_{\mathrm{hom}} \;<\; 35.$$

<p align="center">
  <img src="figures/arcsine_planar_instability.png" alt="Arcsine planar counterexample and global stability phase diagram" width="100%">
</p>

<p align="center">
  <img src="figures/angular_coboundary_and_chebyshev.png" alt="Angular Green reward, coboundary potential, and certified thresholds" width="100%">
</p>

---

### 2. Super-Silver Correlated Random Schedule and Strict Separation from Deterministic Limits

For every smooth convex function $f\in\mathcal{F}_{0,M}(\mathbb{R}^d)$ in arbitrary finite dimension $d$, we construct an oblivious recursively correlated random stepsize schedule (requiring one fair coin per four-block level, with bridge parameters $(3/5, 247/300, 5/12)$ on the high branch and $(1/4, 88/75, 5/12)$ on the low branch, mass gain $r = 146/25 = 5.84 > (1+\sqrt{2})^2$) attaining worst-case expected last-iterate objective error

$$\sup_{f\in\mathcal{F}_{0,M}}\frac{\mathbb{E}[f(x_N) - f_*]}{M\|x_0 - x_*\|^2} \;=\; O\!\left(N^{-p}\right), \qquad p = \log_4\!\left(\frac{146}{25}\right) \in (1.272984,\; 1.272985),$$

strictly exceeding the deterministic silver exponent $p_{\mathrm{sil}} = \log_2(1+\sqrt{2}) \approx 1.271553$. By periodic restarts, this yields strongly convex complexity $O(\kappa^{1/p}\log(1/\epsilon))$ on $\mathcal{F}_{m,M}$ with $1/p \in (0.785555, 0.785556) < 0.786441$.

- **Relationship to Jeong–Hong ([arXiv:2611.30100](https://arxiv.org/abs/2611.30100)):** Ye–Liu, Liu–Ye, and Jeong–Hong prove that $p_{\mathrm{sil}} = \log_2(1+\sqrt{2})$ is sharp (down to constant factors) for every predetermined deterministic stepsize sequence ($\forall h\ \exists f_h$). Because oblivious randomization reverses the quantifier order ($\exists \mu\ \forall f$), our theorem establishes a **strict exponent-level separation between randomized and predetermined deterministic stepsize schedules** on general smooth convex functions.
- **Exact $N=2$ separation:** Even at horizon $N=2$, an explicit two-branch random schedule achieves worst-case expected gap at most $77/1192 \approx 0.064597$, strictly beating the certified deterministic lower bound $659/10000 = 0.0659$.

<p align="center">
  <img src="figures/super_silver_separation.png" alt="7-node coupled tree and super-silver exponent separation" width="100%">
</p>

---

### 3. Sharp Limits and Gains of i.i.d. and Few-Length Schedules

- **Exact i.i.d. expected-error optimality:** Constant steps uniquely minimize worst-case expected terminal error among all i.i.d. nonnegative stepsize laws (even horizon-dependent laws and exchangeable mixtures) on both $\mathcal{F}_{0,M}$ and $\mathcal{F}_{m,M}$.
- **Few-step-length obstruction:** Any schedule using $K = o(\log\kappa)$ distinct step lengths (even adaptively or with arbitrary correlations) loses all polynomial acceleration in $\kappa$ in the almost-sure root metric (explicit constants $128\cdot 65^K$ and $128\cdot 129^K$).
- **No $O(\sqrt{\kappa})$ for i.i.d. laws on planar objectives:** No i.i.d. stepsize law achieves $O(\sqrt{\kappa})$ complexity on $\mathcal{F}_{m,M}(\mathbb{R}^2)$ in the root metric, and stable i.i.d. laws suffer a strict polynomial loss.
- **Two-point i.i.d. constant-factor gain:** Despite the exponent obstruction, a two-point i.i.d. schedule ($h/M$ with probability $1-p$ and $1/m$ with probability $p = th/\kappa$) strictly beats the best constant step $2/(M+m)$ in the almost-sure root metric across all finite dimensions, raising the leading coefficient from $2$ to $>2.16$ explicitly for $\kappa\ge 2^{20}$ (at $h=3/2$) and to $>2.9002$ asymptotically (at $h=19999/10000, t=3/5$).

<p align="center">
  <img src="figures/random_stepsize_landscape.png" alt="Two-point i.i.d. gain and stepsize acceleration landscape" width="100%">
</p>

---

## Certified Summary Table

| Theorem / Proposition | Claim | Exact Certificate & Audit |
|---|---|---|
| Theorem 1.1 (`paper/main.tex`) | 1-line planar $f_{m,M}$: $\gamma \in [0.28477, 0.29062]$, $\kappa_* \in (48, 50)$ | `certificates/circle.json` (7,896 leaves), `lean/Quadrants.lean`, `lean/Reachability.lean` |
| Proposition 3.5 (`paper/fans.tex`) | 2-hinge ($\kappa_*\in(40,41)$), uniform 12-cone ($(35,36)$), nonuniform 12-cone ($(34,35)$) | `certificates/{fan,twelve,moving}.json`, `lean/Fans.lean` |
| Propositions 3.2–3.3 (`anglepair.tex`, `class-value.tex`) | Universal all-dimension contraction through $\kappa = 8.00001$ | `certificates/{angle-pair,class-value,shifted-value}.json`, `lean/AnglePair.lean`, `lean/ClassValue.lean` |
| Proposition 3.4 (`homogeneous-gauge.tex`) | All-dimension 2-homogeneous contraction through $\kappa = 9.07$ ($\Gamma \le 0.690000$) | `certificates/homogeneous-gauge.json` (133,353 boxes) |
| Section 5 (`paper/main.tex`) | Discrete Chebyshev nodes $K=3,4,5$ diverge on $f_{m,M}$ for $\kappa\ge 1000, 55, 49$ | `certificates/grid-{3,4,5}.json` |
| Theorem 6.1 & Cor. 6.2 (`recursive.tex`) | Correlated 4-block random schedule: $p = \log_4(146/25) \in (1.272984, 1.272985)$, $N=2$: $77/1192 < 0.0659$ | `certificates/{recursive-four-block,pep-two-step}.json`, `paper/multipliers.tex`, `lean/Recursive.lean`, `lean/TwoStep.lean` |
| Theorem 7.1 (`iid.tex`) | Constant steps uniquely optimal for i.i.d. expected terminal error | `iid_certificate.py` |
| Theorem 7.2 & Prop. 7.3 (`rare-endpoint.tex`) | Two-point i.i.d. root-metric coefficient $> 54/25$ ($\kappa\ge 2^{20}$) and $> 2.9002$ asymptotically | `rare_endpoint_certificate.py`, `lean/RareEndpoint.lean` |
| Theorem 7.4 & Cor. 7.5 (`scales.tex`) | Exclusion of $O(\sqrt{\kappa})$ for all i.i.d. laws on planar $\mathcal{F}_{m,M}$ | `stable_certificate.py`, `lean/StableScale.lean` |

---

## Reproducing Verification

### 1. Exact Python Rational Auditor (Zero External Dependencies)

Requires only Python 3.9+ standard library (`-B -S` disables bytecode and site-packages):

```bash
python3 -B -S verify.py
```

The verifier re-checks every Hessian bound, four-stage Doeblin reachability, all angular coboundary certificates, all three planar cone fans, the 2-step angle-pair and normalized-value all-dimension contraction boxes, the 2-homogeneous complementary gauge, the 79-multiplier $14\times 14$ Gram matrix $LDL^T$ factorization (cross-checked identically against both `paper/multipliers.tex` and `lean/Recursive.lean`), all 32 depth-two recursive paths, exact $N=2$ separation, i.i.d. expected-error identities, stable-scale bounds, and two-point i.i.d. root-metric inequalities. Reference output is saved in [`verification.txt`](verification.txt).

### 2. Lean 4.14.0 Zero-Axiom Kernel Audit

```bash
sh lean/run-audit.sh
```

Every one of the 9 standalone Lean 4.14.0 files under [`lean/`](lean/) compiles with `lean --trust=0`, depends on **zero axioms** (no `propext`, no `Classical.choice`, no `Quot.sound`), and contains no `sorry`, `axiom`, `native_decide`, or `unsafe` declarations. Reference output is saved in [`lean/axiom-audit.txt`](lean/axiom-audit.txt).

### 3. Regenerating Publication Figures and Compiling the Manuscript

```bash
# Regenerate figures (requires matplotlib + numpy, e.g. via uv)
uv run --with matplotlib --with numpy python3 scripts/generate_figures.py

# Compile paper/main.pdf (e.g. with tectonic or pdflatex)
cd paper && tectonic main.tex
```

---

## Trust Boundary

- **Mechanically verified by Lean 4.14.0 (`--trust=0`, zero axioms):** Exact quadrant eigenvalue/commutator/minorization inequalities (`Quadrants.lean`), 4-stage backward cone reachability (`Reachability.lean`), all three planar fan matrices (`Fans.lean`), Bernstein box identities for angle pairs (`AnglePair.lean`), normalized-value envelope inequalities (`ClassValue.lean`), the full 79-multiplier 7-node recursive $14\times 14$ Gram matrix $LDL^T$ factorization (`Recursive.lean`), exact $N=2$ separation (`TwoStep.lean`), stable-scale algebraic constants (`StableScale.lean`), and two-point i.i.d. polarized identities (`RareEndpoint.lean`).
- **Mechanically verified by zero-dependency exact rational Python (`verify.py`):** All finite interval-arithmetic subdivisions (`circle.json`, `grid-{3,4,5}.json`, `fan.json`, `twelve.json`, `moving.json`, `angle-pair.json`, `class-value.json`, `shifted-value.json`, `homogeneous-gauge.json`), outward-rounded rational logarithms and exponent inequalities, and byte-exact cross-consistency between JSON, LaTeX, and Lean tables.
- **Analytic arguments in `paper/main.tex`:** Green's-function expectation identity, Doeblin ergodicity and martingale strong laws, real-analytic smoothing supermartingale bound, recursive block induction across arbitrary depth $k$, and scaling limits.

---

## Repository Structure

```text
.
├── paper/                      # Self-contained flagship LaTeX manuscript & compiled main.pdf
├── certificates/               # Exact integer/rational JSON certificates & documentation
├── lean/                       # 9 standalone zero-axiom Lean 4.14.0 proof modules & run-audit.sh
├── figures/                    # 4 publication-grade figures (300 DPI PNG + vector PDF)
├── scripts/                    # Reproducible figure generation script
├── verify.py                   # Top-level zero-dependency exact rational verification suite
├── *.py                        # Modular rational certificate verifiers & recursive schedule generator
├── verification.txt            # Recorded full output of `python3 -B -S verify.py`
├── literature.md               # Literature summary through November 29, 2026
├── CITATION.cff                # Machine-readable citation metadata
└── .github/workflows/verify.yml# Automated CI running Python verifier + Lean 4.14.0 audit
```

---

## Citation

```bibtex
@misc{wang2026randomstepsizegd,
  author       = {Wang, YiFan},
  title        = {Arcsine Instability and Super-Silver Acceleration for Random-Stepsize Gradient Descent on General Smooth Convex Functions},
  year         = {2026},
  month        = nov,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.24653003},
  url          = {https://doi.org/10.5281/zenodo.24653003}
}
```

## Acknowledgments

AI tools were used to assist with exploration and verification.
