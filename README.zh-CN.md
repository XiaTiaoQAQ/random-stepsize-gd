# 一般光滑凸函数上随机步长梯度下降的 Arcsine 不稳定性与超银步长加速

[![Verification](https://github.com/XiaTiaoQAQ/random-stepsize-gd/actions/workflows/verify.yml/badge.svg)](https://github.com/XiaTiaoQAQ/random-stepsize-gd/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24653003.svg)](https://doi.org/10.5281/zenodo.24653003)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

[English](README.md) | **简体中文**

**作者：** YiFan Wang（王逸凡，`wangyifan@404.fan`）  
**论文全文：** [`paper/main.pdf`](paper/main.pdf)  
**永久归档 DOI（`v1.0.0`）：** [10.5281/zenodo.24653003](https://doi.org/10.5281/zenodo.24653003)（全版本 Concept DOI：[10.5281/zenodo.24653002](https://doi.org/10.5281/zenodo.24653002)）  
**形式化与精确验证：** 零依赖精确有理数 Python 核验器（`verify.py`）+ Lean 4.14.0 零公理内核审计（`lean/`）

---

## 研究背景

在论文 *Acceleration by random stepsizes: hedging, equalization, and the Arcsine stepsize schedule*（*Foundations of Computational Mathematics*，[arXiv:2412.05790v2](https://arxiv.org/abs/2412.05790v2)）中，Altschuler 与 Parrilo 证明了独立同分布（i.i.d.）的 Arcsine 逆步长梯度下降在正交可分离的光滑强凸函数上可达到最优 $O(\sqrt{\kappa}\log(1/\epsilon))$ 加速速率，并在第 6 节明确提出了两个开放问题：

1. **Arcsine 步长调度能否在一般非可分离光滑强凸函数上保持同样的完全加速？**
2. **如果不能，是否存在其他随机步长调度能够在一般光滑凸函数上严格超越确定性银步长（Silver）收敛指数 $\log_2(1+\sqrt{2})$？**

本仓库提供完整的核心定理手稿、精确有理数证书、零第三方依赖 Python 核验套件与 Lean 4.14.0 零公理形式化验证，对上述两个开放问题给出直接解答。

---

## 核心结论

### 1. Arcsine 步长的显式二维反例与全维度稳定性上下界夹逼

考虑如下一行显式构造的非可分离二维光滑强凸函数 $f_{m,M}\in\mathcal{F}_{m,M}(\mathbb{R}^2)$，其中 $c=(M+m)/2$，$h=(M-m)/2$，$(a,b,d)=(13/25, 3/5, 1/4)$：

$$f_{m,M}(x,y) = \frac{c}{2}(x^2 + y^2) + \frac{h}{2}\!\left(\frac{13}{25}x|x| + \frac{6}{5}xy + \frac{1}{4}y|y|\right).$$

对任意确定性非最优初值 $z_0 \neq 0$，i.i.d. Arcsine 梯度下降满足几乎必然收敛 $\lim_{n\to\infty}\frac{1}{n}\log(\|z_n\|/\|z_0\|) = \log q(\kappa) + \gamma$（且 $R_n \to q e^\gamma$ 在 $L^1$ 中成立），其中漂移偏移量 $\gamma \in [0.28477, 0.29062]$ 与 $(m,M)$ 无关，$q(\kappa) = (\sqrt{\kappa}-1)/(\sqrt{\kappa}+1)$。因此对一切 $\kappa \ge 50$（精确阈值 $\kappa_* \in (48, 50)$），该算法以概率 $1$ 指数级发散。由于一维情形受可分离定理保护，二维是可能出现反例的最小维度。

- **全局实解析光滑化：** 将 $x|x|/2, y|y|/2$ 替换为 $J_e(t)=\int_0^t(\sqrt{s^2+e^2}-e)\,ds$ 得到全局实解析函数 $F_e \in \mathcal{F}_{m,M}(\mathbb{R}^2)$；在 $\kappa\ge 50$ 时，当 $\|z_0\|\to\infty$ 其指数级逃逸概率一致趋于 $1$。
- **离散 Chebyshev 节点调度：** 在 $K=3,4,5$ 个 Chebyshev 节点上独立均匀采样虽对一切二次型收敛，但在 $f_{m,M}$ 上分别于 $\kappa \ge 1000, 55, 49$ 时几乎必然指数发散。
- **更紧的平面分段扇形反例：** 2-铰链、均匀 12-扇区与非均匀 12-扇区平面函数将 Arcsine 发散阈值进一步压缩至所有 $\kappa \ge 35$（精确阈值 $\kappa_* \in (34, 35)$）。
- **全维度一致收缩保证：** 结合两步角度对与归一化函数值条件漂移证书，证明对任意有限维 $d$ 下的**所有** $f\in\mathcal{F}_{m,M}(\mathbb{R}^d)$，Arcsine 步长在 $\kappa \le 8.00001$ 时均几乎必然指数收缩；对正 $2$-齐次函数通过互补凸规范（complementary gauge）进一步提升至 $\kappa \le 9.07$，从而将全维度临界发散阈值严格夹逼在：

$$8.00001 \;\le\; \kappa_{\inf} \;<\; 35, \qquad 9.07 \;<\; \kappa_{\mathrm{hom}} \;<\; 35.$$

<p align="center">
  <img src="figures/arcsine_planar_instability.png" alt="二维反例几何结构与 Arcsine 稳定性相图" width="100%">
</p>

<p align="center">
  <img src="figures/angular_coboundary_and_chebyshev.png" alt="精确角度漂移函数、上边缘势函数与认证阈值汇总" width="100%">
</p>

---

### 2. 超银步长（Super-Silver）相关随机调度与确定性极限的严格分离

对任意有限维一般光滑凸函数 $f\in\mathcal{F}_{0,M}(\mathbb{R}^d)$，我们构造了一种完全非自适应（oblivious）的四块递归相关随机步长调度：每一递归层级仅抛掷一枚均匀硬币，高分支桥接参数为 $(3/5, 247/300, 5/12)$，低分支为 $(1/4, 88/75, 5/12)$，单层质量增益 $r = 146/25 = 5.84 > (1+\sqrt{2})^2$。该调度在末迭代期望函数值误差下达到：

$$\sup_{f\in\mathcal{F}_{0,M}}\frac{\mathbb{E}[f(x_N) - f_*]}{M\|x_0 - x_*\|^2} \;=\; O\!\left(N^{-p}\right), \qquad p = \log_4\!\left(\frac{146}{25}\right) \in (1.272984,\; 1.272985),$$

严格超越确定性银步长指数 $p_{\mathrm{sil}} = \log_2(1+\sqrt{2}) \approx 1.271553$。通过周期重启，其在 $\mathcal{F}_{m,M}$ 上给出 $O(\kappa^{1/p}\log(1/\epsilon))$ 复杂度，其中 $1/p \in (0.785555, 0.785556) < 0.786441$。

- **与 Jeong–Hong ([arXiv:2611.30100](https://arxiv.org/abs/2611.30100)) 确定性下界的关系：** Ye–Liu、Liu–Ye 及 Jeong–Hong（2026 年 11 月 23 日）证明银步长指数对任意预先确定的确定性步长序列均达到常数级紧下界（量词顺序 $\forall h\ \exists f_h$）。非自适应随机化翻转了量词顺序（$\exists \mu\ \forall f$），因此本工作与确定性下界共同确立了**一般光滑凸函数上随机步长与确定性步长之间严格的指数级分离**。
- **两步精确分离（$N=2$）：** 仅在两步情形下，显式双分支随机调度即可将最坏情况期望误差压至 $77/1192 \approx 0.064597$，严格优于经分支定界认证的确定性下界 $659/10000 = 0.0659$。

<p align="center">
  <img src="figures/super_silver_separation.png" alt="7 节点耦合四块树与超银指数分离" width="100%">
</p>

---

### 3. 独立同分布（i.i.d.）与少步长调度的能力边界与常数增益

- **i.i.d. 期望误差的精确最优性：** 在所有 i.i.d. 非负步长分布中（甚至允许随迭代步数变化及可交换混合），常数步长在普通光滑凸类与强凸类上均唯一最小化最坏情况期望末迭代误差。
- **有限步长集合障碍：** 任意仅使用 $K = o(\log\kappa)$ 种不同步长值的调度（无论如何相关或自适应选取）在几乎必然根度量下均无法获得关于 $\kappa$ 的多项式级加速（显式常数 $128\cdot 65^K$ 与 $128\cdot 129^K$）。
- **平面上 i.i.d. 无法达到 $O(\sqrt{\kappa})$：** 任何 i.i.d. 步长分布在二维 $\mathcal{F}_{m,M}(\mathbb{R}^2)$ 上均无法实现 $O(\sqrt{\kappa})$ 根度量加速，且稳定 i.i.d. 分布必然伴随严格的多项式阶损失。
- **两点 i.i.d. 调度的常数级严格增益：** 尽管存在指数障碍，简单的两点 i.i.d. 分布（以概率 $1-p$ 取短步 $h/M$，以概率 $p=th/\kappa$ 取长步 $1/m$）在任意有限维几乎必然根度量下仍可严格击败最优常数步长 $2/(M+m)$，将主导收敛系数从 $2$ 显式提升至 $>2.16$（$\kappa\ge 2^{20}, h=3/2$），渐近提升至 $>2.9002$（$h=19999/10000, t=3/5$）。

<p align="center">
  <img src="figures/random_stepsize_landscape.png" alt="两点 i.i.d. 常数增益与步长加速全景图" width="100%">
</p>

---

## 核心结果与证书索引

| 定理 / 命题 | 结论摘要 | 对应精确证书与形式化文件 |
|---|---|---|
| 定理 1.1（`paper/main.tex`） | 一行二维反例 $f_{m,M}$：$\gamma \in [0.28477, 0.29062]$，$\kappa_* \in (48, 50)$ | `certificates/circle.json`（7,896 个叶单元）、`lean/Quadrants.lean`、`lean/Reachability.lean` |
| 命题 3.5（`paper/fans.tex`） | 2-铰链（$(40,41)$）、均匀 12-扇区（$(35,36)$）、非均匀 12-扇区（$(34,35)$） | `certificates/{fan,twelve,moving}.json`、`lean/Fans.lean` |
| 命题 3.2–3.3（`anglepair.tex`, `class-value.tex`） | 全维度一致收缩直至 $\kappa = 8.00001$ | `certificates/{angle-pair,class-value,shifted-value}.json`、`lean/AnglePair.lean`、`lean/ClassValue.lean` |
| 命题 3.4（`homogeneous-gauge.tex`） | 全维度正 $2$-齐次函数一致收缩直至 $\kappa = 9.07$（$\Gamma \le 0.690000$） | `certificates/homogeneous-gauge.json`（133,353 个盒子） |
| 第 5 节（`paper/main.tex`） | $K=3,4,5$ 离散 Chebyshev 节点在 $f_{m,M}$ 上分别于 $\kappa\ge 1000, 55, 49$ 发散 | `certificates/grid-{3,4,5}.json` |
| 定理 6.1 与推论 6.2（`recursive.tex`） | 四块相关随机调度：$p = \log_4(146/25) \in (1.272984, 1.272985)$；$N=2$：$77/1192 < 0.0659$ | `certificates/{recursive-four-block,pep-two-step}.json`、`paper/multipliers.tex`、`lean/Recursive.lean`、`lean/TwoStep.lean` |
| 定理 7.1（`iid.tex`） | i.i.d. 期望末迭代误差的最优解唯一为常数步长 | `iid_certificate.py` |
| 定理 7.2 与命题 7.3（`rare-endpoint.tex`） | 两点 i.i.d. 根度量主导系数 $> 54/25$（$\kappa\ge 2^{20}$）且渐近 $> 2.9002$ | `rare_endpoint_certificate.py`、`lean/RareEndpoint.lean` |
| 定理 7.4 与推论 7.5（`scales.tex`） | 排除一切 i.i.d. 分布在平面 $\mathcal{F}_{m,M}$ 上达到 $O(\sqrt{\kappa})$ | `stable_certificate.py`、`lean/StableScale.lean` |

---

## 本地复现与核验

### 1. 零依赖 Python 精确有理数核验

仅需 Python 3.9+ 标准库（`-B -S` 禁用字节码与任何第三方包）：

```bash
python3 -B -S verify.py
```

脚本将逐项复核所有 Hessian 界、4 步 Doeblin 可达性、连续与离散角度上边缘证书、全部三族平面扇形、全维度收缩盒子、正 $2$-齐次互补规范、79 乘子 $14\times 14$ Gram 矩阵 $LDL^T$ 分解（并与 `paper/multipliers.tex` 和 `lean/Recursive.lean` 中的整数表逐项交叉校验）、全部 32 条二层递归路径、两步精确分离以及 i.i.d. 相关不等式。完整参考日志见 [`verification.txt`](verification.txt)。

### 2. Lean 4.14.0 零公理内核审计

```bash
sh lean/run-audit.sh
```

[`lean/`](lean/) 下的全部 9 个独立 Lean 4.14.0 文件均以 `lean --trust=0` 编译，不依赖任何公理（不含 `propext`、`Classical.choice`、`Quot.sound`），不含 `sorry`、`axiom`、`native_decide` 或 `unsafe`。参考日志见 [`lean/axiom-audit.txt`](lean/axiom-audit.txt)。

### 3. 重绘论文插图与编译 PDF

```bash
# 重新生成 4 张高质量图表（需 matplotlib + numpy）
uv run --with matplotlib --with numpy python3 scripts/generate_figures.py

# 编译论文 PDF（使用 tectonic 或 pdflatex）
cd paper && tectonic main.tex
```

---

## 引用方式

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

## 致谢

本研究使用了 AI 工具辅助探索与验证。
