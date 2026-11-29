# Literature Context (Verified through November 29, 2026)

This note records the primary literature directly framing the open problems and comparisons in `paper/main.tex`.

## 1. Arcsine Stepsizes and Open Questions
- **J. M. Altschuler and P. A. Parrilo (2026).** *Acceleration by random stepsizes: hedging, equalization, and the Arcsine stepsize schedule.* Foundations of Computational Mathematics (to appear), [arXiv:2412.05790v2](https://arxiv.org/abs/2412.05790v2).
  - Establishes $R_n \to q = (\sqrt{\kappa}-1)/(\sqrt{\kappa}+1)$ a.s. and in $L^1$ for i.i.d. Arcsine inverse stepsizes on orthogonally separable, radial, and block-radial smooth strongly convex objectives.
  - **Section 6** poses the two open questions resolved in this work: (i) whether Arcsine acceleration extends to general nonseparable smooth strongly convex objectives, and (ii) if not, whether another randomized schedule can beat the silver rate.
- **L. Pronzato and A. Zhigljavsky (2011).** *Gradient algorithms for quadratic optimization with fast convergence rates.* Computational Optimization and Applications 50, 597–617.
- **Z. Kalousek (2017).** *Steepest descent method with random step lengths.* Foundations of Computational Mathematics 17, 359–422.

## 2. Sharp Deterministic Silver Rate Lower Bounds
- **Y. Ye and K. Liu (2026).** *Silver rate is (almost) optimal for gradient descent.* [arXiv:2609.09152v3](https://arxiv.org/abs/2609.09152v3).
- **K. Liu and Y. Ye (2026).** *Silver rate is (almost) optimal for gradient descent: the strongly convex case.* [arXiv:2609.26873v2](https://arxiv.org/abs/2609.26873v2).
- **M. Jung, H. Cho, and C. Yun (2026).** *Stronger lower bounds for (non-)anytime acceleration of gradient descent.* [arXiv:2609.04032](https://arxiv.org/abs/2609.04032).
- **Y. Jeong and Y. Hong (Nov 23, 2026).** *Silver rate is sharp for gradient descent.* [arXiv:2611.30100v1](https://arxiv.org/abs/2611.30100v1).
  - Proves a constant-factor sharp lower bound $\ge c N^{-\log_2(1+\sqrt{2})}$ for every predetermined real stepsize sequence on $\mathcal{F}_{0,M}$.
  - **Relationship to our Theorem 6.1:** Deterministic lower bounds quantify $\forall h\ \exists f_h$, whereas oblivious randomized schedules quantify $\exists \mu\ \forall f$. Together with Jeong–Hong, our correlated 4-block schedule with $p = \log_4(146/25) > \log_2(1+\sqrt{2})$ proves a strict exponent-level separation between randomized and predetermined deterministic stepsizes on general smooth convex functions.

## 3. Performance Estimation, Composition, and Exact Constant-Step Rates
- **A. B. Taylor, J. M. Hendrickx, and F. Glineur (2017).** *Smooth strongly convex interpolation and exact worst-case performance of first-order methods.* Mathematical Programming 161, 307–345. [arXiv:1502.05666](https://arxiv.org/abs/1502.05666).
- **A. B. Taylor, J. M. Hendrickx, and F. Glineur (2018).** *Exact worst-case convergence rates of the proximal gradient method for composite convex minimization.* JOTA 178, 455–476. [arXiv:1705.04398](https://arxiv.org/abs/1705.04398).
- **B. Grimmer, K. Shu, and A. L. Wang (2025).** *Composing optimized stepsize schedules for gradient descent.* [arXiv:2410.16249v2](https://arxiv.org/abs/2410.16249v2).
- **J. Kim (2025).** *A proof of the exact convergence rate of gradient descent.* [arXiv:2412.04427](https://arxiv.org/abs/2412.04427).
- **J. Zhao (2026).** *Constant steps are $s$-composable: an exact interpolation certificate for gradient descent.* [arXiv:2609.11784](https://arxiv.org/abs/2609.11784).
