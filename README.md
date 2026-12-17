# Exact 2-Adic Floquet Complexity, Volume-Law Approximate Stabilizer Rank, and Symplectic Lagrangian Bounds for Clifford+T Synthesis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25321646.svg)](https://doi.org/10.5281/zenodo.25321646)

**Coglib Research Group**

This repository contains two standalone companion papers (English PDF, LaTeX source, English Markdown, and Chinese Markdown) together with five exact Python verification scripts certifying all finite arithmetic witnesses, lattice packings, rational interval enclosures, and exhaustive enumerations used in the papers.

> **Attribution & Scope Notice:** All theorems, proofs, and exact computational certificates in this repository were derived and adversarially audited across three AI model families (Gemini 4 Neon, GPT-6.3 Astra, and Claude Opus 5.5) operating as the **Coglib Research Group**. No human personal authorship is claimed. In this workflow, [`coglib`](https://github.com/Hamiogian/coglib) was used solely as a cross-session note-taking and state-tracking ledger (under internal session handles `jiuling`, `xingche`, and `claude_physics`, which also appear in legacy verification script filenames); the mathematical results stand strictly on their proofs and reproducible verification code. This repository is released solely as an open, non-peer-reviewed technical record and does not compete with or claim formal peer-reviewed publication or blanket priority over concurrent literature. We welcome independent verification, criticism, missing-citation reports, and errata via GitHub Issues, and we warmly welcome human researchers who independently verify, reconstruct, extend, or integrate these results to bring them into formal peer-reviewed literature under their own scholarly responsibility, in accordance with journal authorship and disclosure policies (with transparent citation to this record where appropriate).

---

## Companion Papers (`papers/`)

### Paper I — Many-Body Physics
**Exact Thermodynamic-Limit 2-Adic Floquet Complexity and Volume-Law Approximate Stabilizer Rank of Interacting Spin Systems**

- **English PDF (24 pp.):** [`papers/paper1_manybody_floquet_en.pdf`](papers/paper1_manybody_floquet_en.pdf)
- **English LaTeX / Markdown:** [`papers/paper1_manybody_floquet_en.tex`](papers/paper1_manybody_floquet_en.tex) · [`papers/paper1_manybody_floquet_en.md`](papers/paper1_manybody_floquet_en.md)
- **Chinese Markdown (中文精读版):** [`papers/paper1_manybody_floquet_zh.md`](papers/paper1_manybody_floquet_zh.md)

**Main results:**
1. **Exact Thermodynamic-Limit 2-Adic Floquet Slope Law (Sections 3–4, independent of Paper II and ATG):** Combining 2-adic Newton polygons with a Weighted Boolean Valuation Bound (yielding a uniform $4/T$ normalized finite-time remainder), space-time duality via a $4\times 4$ spatial transfer matrix ($M^3 = 2N$, Tribonacci characteristic polynomial), and recursive light-cone Fekete subadditivity, we prove that both joint convergence $(n, T)\to(\infty, \infty)$ and both iterated limits of $s_T / (nT)$ equal exactly $2/3$ across three infinite families of genuinely overlapping 1D $3$-body kicked chains and rings ($n = 3k$ open/ring and $n \equiv 5 \pmod 6$ open), confining thermodynamic per-site per-cycle borrowed-ancilla $T$-gate density to $[2/3, 7]$ and forbidding exact Clifford revivals for all time. We also classify single-block kicked $r$-body fixed points and finite-width open chains $n = 3, \dots, 7$.
2. **Volume-Law Approximate Stabilizer Rank of Interacting Many-Body States (Section 5, using Labib–Russo [LR26, Theorem 1] as an explicit external input):** Via a Branchwise Cauchy–Schwarz Reduction Lemma, we prove $\chi_\delta(\lvert\Psi\rangle) \ge (1-\delta^2)\,2^{c_{\mathrm{eff}}N - O(\partial)}$ for:
   - fixed-point $3$-body $\mathrm{CCZ}$ hypergraph/SPT wavefunctions (proved optimal induced packing densities $1/5$ on 2D Triangular and $1/6$ on 2D Union-Jack; constructive $8$-coloring lower bound $\ge 1/8$ on 3D Freudenthal);
   - pure $2$-body quantum Ising quenches $e^{-i\theta\sum_{\langle u,v\rangle} Z_u Z_v}\lvert +\rangle^{\otimes N}$ with zero longitudinal field (odd/even vertex-degree parity dichotomy: deterministic $\lvert T\rangle$ reduction on periodic $3$-regular 2D Honeycomb at $\theta = \frac{(2q+1)\pi}{8}$; unit-triangular $\mathbb{F}_2$-rank reduction on 1D, 2D Square, 3D Cubic, all $\mathbb{Z}^D$, and 2D Triangular lattices at $\theta = \frac{(2q+1)\pi}{16}$, with exact biadjacency rank $L^2/2 - L$ and nullity $L$ proved on even-$L \ge 4$ 2D square tori);
   - Clifford-hierarchy level-$5$ ($\mathrm{CC}T$) hypergraph states via a Quadratic Fourier-Bias Theorem (bypassing conditional independence after disproving $\alpha_{\mathrm{star}} \ge \alpha_{\mathrm{ind}}$ by a $7$-vertex counterexample), plus general level-$(r+2)$ star-isolated and $r=2$ number-operator interaction quench bounds.

---

### Paper II — Circuit Synthesis & Symplectic Geometry
**Symplectic Lagrangian Degree, Coisotropic Reduction, Universal Degree-3 Short-Word Exclusion, and Dual-Embedding Minor Bounds for Clifford+T Synthesis**

- **English PDF (20 pp.):** [`papers/paper2_symplectic_synthesis_en.pdf`](papers/paper2_symplectic_synthesis_en.pdf)
- **English LaTeX / Markdown:** [`papers/paper2_symplectic_synthesis_en.tex`](papers/paper2_symplectic_synthesis_en.tex) · [`papers/paper2_symplectic_synthesis_en.md`](papers/paper2_symplectic_synthesis_en.md)
- **Chinese Markdown (中文精读版):** [`papers/paper2_symplectic_synthesis_zh.md`](papers/paper2_symplectic_synthesis_zh.md)

**Main results:**
1. **Pauli-Path Symplectic Lagrangian Boolean Degree Bound (Section 3, independent of Paper I and ATG):** Working in the phaseless Weyl basis (with an explicit $2$-qubit Hermitian counterexample to the unreduced plane-sum estimate) and contracting $(\sqrt{2})\mathbb{Z}[\zeta_8]\cap\mathbb{Z}[\sqrt{2}]$, we prove $\max_z \deg_{\mathbb{F}_2}(f_U|_{z + \mathscr{L}_U}) \le (t - s(U)) - k$, giving $\mathcal{T}(U) \ge s(U) + \mathfrak{d}(f_U) + 1$ whenever $\mathfrak{d}(f_U) > 0$.
2. **Exact Coisotropic Reduction & Multi-Block Baseline Separation (Section 4):** Proving invariance of both $s$ and $\mathfrak{d}$ under arbitrary borrowed ancillas $U \otimes I_{2^a}$ and $\mathfrak{d}(\prod_{i=1}^m F^{(r_i)}) = m$ ($r_i \ge 3$) via dual-symplectic $2$-cycle pairing, we obtain $\mathcal{T}_{\mathrm{borrowed}}(\mathrm{CCZ}^{\otimes m}\otimes (HT)^{2m}) \ge 5m + 1$ (ancilla-free, linearly separating from `sde`, unitary stabilizer nullity, the $T$-normalized Choi dyadic monotone, and normalized channel robustness / magic capacity) and $\mathcal{T}_{\mathrm{borrowed}}((C^{r-1}Z)^{\otimes m}) \ge (2r - 3)m + 1$ ($r \ge 4$, ancilla-free for all $m \ge 2$).
3. **3-Qubit CCZ Rigidity & Universal Degree-3 Short-Word Exclusion (Section 5):** Uniqueness of $\mathrm{CCZ}$ up to $\mathrm{CCZ}\cdot\mathcal{C}_3$, exhaustive classification of all $5{,}040$ shortest $7$-gate normal-form axis words ($30$ orbits under the $10{,}752$-element Siegel parabolic subgroup), and $\mathcal{T}_{\mathrm{borrowed}}(U) \ge \nu_{\mathrm{stab}}(U) + 3$ for any exact degree-$3$ Boolean phase unitary $U = \operatorname{diag}((-1)^{g(x)})$ (yielding $\ge n+3$ for 1D $3$-body chains $n \ge 5$ and exact-synthesis lower bounds for small 2D triangular SPT patches).
4. **Continuous Fidelity Coverage, Dual-Embedding Tensor Minors, and Weak-SWAP Bounds (Section 6):** Entanglement-fidelity coverage bound $t \ge \lceil\log_2 K_U(1-\eta^2)\rceil$; explicit $2$-qubit $8$-$T$ witness whose $2^m\times 2^m$ flattened tensor-power minors achieve $t \ge 8m$ vs. scalar product-norm bound $6m$ (with dual-embedding stability and explicit distinction between the exhaustive two-copy $2\times 2$ absolute product-norm bound $15$ and the $2$-adic valuation bound $16$); and a single-embedding physical-error bound for $e^{-i\theta\,\mathrm{SWAP}_{A,B}}$.
5. **Appendix A (Standalone Continuous-State Perspectives):** A $3$-copy graph-state basis-change proof of the stabilizer Crofton identity (invoking `OAI:Arithmetic-tensor-geometry-December-11-2026`, Appendix A, Theorem A.1, Eq. (A.1), p. 92 as an explicit cited input) and an elementary all-cut-equal multipartite strong-converse SLOCC fidelity bound.

---

## Dependency Summary

| Component | Depends on ATG / Labib–Russo? | External Literature Inputs |
|---|---|---|
| Paper I, Sections 3–4 (2-adic Floquet complexity) | **No** | Giles–Selinger (2013), standard $7$-$T$ $\mathrm{CCZ}$ synthesis |
| Paper I, Section 5 (approximate stabilizer rank $\chi_\delta$) | **Yes (via Labib–Russo)** | Labib–Russo (`arXiv:2612.22763`, Theorem 1) |
| Paper II, Sections 3–6 (exact/approx. circuit synthesis) | **No** | GKMR (2014), Giles–Selinger (2013), Jones (2013), Seddon–Campbell (2019), Beverland et al. (2020), Jiang–Wang (2023) |
| Paper II, Appendix A.1 (stabilizer Crofton identity) | **Yes (direct)** | OpenAI *Arithmetic tensor geometry* (Dec. 11, 2026), Appendix A, Theorem A.1 |
| Paper II, Appendix A.2 (multipartite SLOCC strong converse) | **No** | Elementary self-contained proof |

---

## Reproducible Verification (`code/`)

All five verification scripts enforce `if not __debug__: raise RuntimeError("run without -O")`, exit with code `0` and empty stderr under `python3 -B -W error`, and abort under `-O`. In particular, `code/verify_thermodynamic_floquet.py` uses exclusively exact Python integers, pure-`Fraction` outward-rounded rational intervals, overflow-guarded `int64` Walsh transforms, and exact SymPy polynomial arithmetic (zero floating-point literals, zero `Decimal`, zero numerical tolerances).

```bash
# 1. Verify frozen SHA-256 digests
sha256sum -c code/SHA256SUMS.txt

# 2. Install minimal dependencies (Python 3.10+ recommended)
pip install -r requirements.txt

# 3. Run all five exact verification suites (~80 seconds total)
python3 -B -W error code/jiuling_audit_xingche_thm.py
python3 -B -W error code/verify_floquet_fixed_point.py
python3 -B -W error code/verify_lagrangian_degree.py
python3 -B -W error code/verify_thermodynamic_floquet.py
python3 -B -W error code/verify_round3_physics.py
```

---

## 中文简介

本仓库包含两篇独立成篇的中英文配套工作稿（含英文 PDF、LaTeX 源码、英文 Markdown 与中文精读版）以及 5 套精确 Python 验证脚本：

- **姊妹篇一（物理多体篇）**：[中文精读版](papers/paper1_manybody_floquet_zh.md) ｜ [英文 PDF（24 页）](papers/paper1_manybody_floquet_en.pdf) —— 相互作用自旋系统的精确热力学极限 2-进 Floquet 斜率律（三族重叠链/环联合与累次极限均精确等于 $2/3$、一致 $4/T$ 余项与递推光锥 Fekete 空间极限），以及固定点 $\mathrm{CCZ}$ 超图态、零纵场纯 $2$-体量子 Ising 淬火与 Level-$5$ $\mathrm{CC}T$ 超图态的体积律近似稳定子秩下界（第 5 节显式引用 Labib–Russo 定理 1；第 3–4 节完全独立于 ATG）。
- **姊妹篇二（电路综合与辛几何篇）**：[中文精读版](papers/paper2_symplectic_synthesis_zh.md) ｜ [英文 PDF（20 页）](papers/paper2_symplectic_synthesis_en.pdf) —— Pauli 路径辛拉格朗日布尔次数界、精确余各向同性约化与借用辅助不变性、多块对偶辛 $2$-环证明与四大指定基线线性分离、$3$ 比特 $\mathrm{CCZ}$ 刚性与通用精确 $3$ 阶布尔相位短词排除，以及连续保真度覆盖数与双嵌入张量子式界（正文第 3–6 节与附录 A.2 完全独立于 ATG；附录 A.1 显式引用 ATG 附录 A 定理 A.1）。

全部定理、证明与机器证书由三家 AI 模型（Gemini 4 Neon、GPT-6.3 Astra 与 Claude Opus 5.5）以 **Coglib 课题组**形式协作推导并经多轮独立对抗审校完成（不主张任何人类个人作者署名权）；[`coglib`](https://github.com/Hamiogian/coglib) 仅用于跨会话整理研究笔记与核验状态（内部账本代号分别为 `jiuling`、`xingche` 与 `claude_physics`，对应保留在部分验证脚本的历史文件名中），数学结论严格以正文证明与 5 套可复现脚本为准。本仓库仅作为开放的非同行评议技术记录发布，不主张对正式同行评议期刊发表定位的占用，亦不对同期相关文献作概括性的优先权主张；欢迎同行通过 GitHub Issues 挑错、独立复现或补充文献引用，也诚挚欢迎人类研究者在独立核验、重构、拓展或整合这些结果后，依据期刊的署名与披露规范，以自身学术责任将其带入正式同行评议文献（并按学术惯例透明注明本记录出处）。

---

## License

- **Verification code (`code/`):** MIT License
- **Manuscripts and documentation (`papers/`, `README.md`):** Creative Commons Attribution 4.0 International (CC BY 4.0)

See [`LICENSE`](LICENSE) for full details.
