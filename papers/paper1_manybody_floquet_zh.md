# 相互作用自旋系统的精确热力学极限 2-进 Floquet 复杂度与体积律近似稳定子秩

**作者：** Coglib 课题组  
**日期：** 2026 年 12 月 17 日（姊妹篇 I / 共 II 篇）  
**精确机器核验套件：** `../code/`（`verify_floquet_fixed_point.py`、`verify_round3_physics.py`、`verify_thermodynamic_floquet.py`；均在 `python3 -B -W error` 下零警告通过、在 `-O` 下强制中止，完整 SHA-256 哈希见第 7 节）

> **归属、适用边界与外部文献依赖说明：** 本文全部定理、证明与精确机器核验证书均由三家 AI 模型（Gemini 4 Neon、GPT-6.3 Astra 与 Claude Opus 5.5）以 Coglib 课题组形式协作推导并经独立对抗审校完成（不主张任何人类个人作者署名权）。本文仅作为开放的非同行评议技术记录发布，不主张对正式同行评议期刊发表定位的占用，亦不对同期相关文献作概括性的优先权主张；我们诚挚欢迎人类研究者在独立核验、重构、拓展或整合这些结果后，依据期刊的署名与披露规范，以自身学术责任将其带入正式同行评议文献（并按学术惯例透明注明本记录出处）。本文为**多体物理篇**，与姊妹篇 II（《辛拉格朗日次数、余各向同性约化、通用 $3$ 阶短词排除与 Clifford+$T$ 电路综合的双嵌入子式下界》[CRG-II]）互为配套。本文的热力学极限 Floquet 斜率定理（第 3 节）不依赖姊妹篇 II [CRG-II]（仅以 Giles–Selinger [GS13] 判定精确综合行列式可行性，并以标准 $7$-$T$ $\mathrm{CCZ}$ 综合给出构造性上界）；第 5 节显式以 Labib 与 Russo [LR26, 定理 1] 的有限副本平面张量稳定性内积不等式作为外部文献输入；仅在第 4 节有限宽不动点的多副本增强下界与第 5.2 节小型 2D SPT 贴片的精确综合 $T$-门下界中引用姊妹篇 II [CRG-II] 的结果。全文严格区分精确电路综合 $T$-门数、2-进分母指数 `sde` 与近似稳定子秩 $\chi_\delta$（第 6 节）。

---

## 摘要

我们建立了两套定量的、非微扰的理论框架，用以证明真正存在空间相互作用的量子多体自旋系统中的广延非 Clifford（“魔性 / magic”）复杂度——分别打通了 Floquet Pauli 转移矩阵（PTM）的精确 2-进算术，以及相互作用基态、对称性保护拓扑（SPT）态与淬火多体波函数的体积律近似稳定子秩：

1. **带一致 $4/T$ 余项界与 Fekete 空间极限的精确热力学极限 2-进 Floquet 斜率律（第 3 节）：** 对任意踢动实符号对角幺正演化 $U = D_g H^{\otimes n} = A / 2^{n/2}$，利用 $\rho^{s_T} R_{U^T}$（$\rho = \sqrt{2}$）特征值的代数整性，我们得到匹配渐近 Newton 多边形斜率 $s_T(U) = (2n - 4\beta)T + O_n(1)$ 的**零 $O(1)$ 损失精确下界** $s_T(U) := \operatorname{sde}_\rho(R_{U^T}) \ge 2(n - 2\beta)T$（$\forall T \ge 1$，其中 $\beta = \min_{j > 0,\, c_j \ne 0} v_2(c_j)/j$），并确立尖锐的复苏二分律（$2n - 4\beta = 0 \iff$ 精确有限阶通道恒等复苏）。将普适的**加权布尔赋值界**（对任意满足各单项式权重和 $\sum_{i \in e} w_i \le 1$ 的格点权重 $w_i \in [0, 1/2]$ 与 $W := \sum_i w_i$，均有 $\beta \ge W$ 及一致有限时间上界 $s_T(U) \le 2n(T+1) - 4\lceil(T-1)W\rceil$）与基于 $4 \times 4$ 空间转移矩阵 $M$（满足 $M^3 = 2N$、三次因子 $x^3 - 2x^2 + 2x - 2$ 为 $2$-Eisenstein 多项式、Tribonacci 特征多项式 $\det(xI - N) = x(x^3 - x^2 - x - 1) \equiv x(x+1)^3 \pmod 2$）的**时空对偶**相结合，我们精确钉死了三族真正重叠的 1D 相互作用 $3$-体踢动自旋开链 $U_n^{\mathrm{chain}}$ 与周期环 $U_n^{\mathrm{ring}}$ 的**渐近 2-进 Floquet 斜率**：
   $$\lim_{T \to \infty} \frac{s_T(U_{3k}^{\mathrm{chain}})}{T} = \lim_{T \to \infty} \frac{s_T(U_{3k}^{\mathrm{ring}})}{T} = 2k = \frac{2}{3}n \quad (n = 3k,\; \forall k \ge 1), \qquad \lim_{T \to \infty} \frac{s_T(U_n^{\mathrm{chain}})}{T} = \frac{2n - 4}{3} \quad (\forall n \equiv 5 \pmod 6),$$
   并给出零 $O(1)$ 损失下界与一致余项 $0 \le s_T - (2n - 4W)T \le 2n + 4W \le 4n$（归一化误差 $\le 4/T$，与系统尺寸 $n$ 完全无关）。结合递推光锥边界缺陷的 Fekete 次可加性证明（确立固定 $T$ 下空间极限 $\lim_{n \to \infty} s_T / n$ 的存在性），我们严格证明了沿任意序列 $n, T \to \infty$ 的**联合收敛**以及**两种累次极限**均精确等于 $2/3$，从而将热力学每格点每周期 Clifford+$T$ 门密度的 $\liminf/\limsup$ 锁定在 $[2/3, 7]$ 内，并永久排除了任意时刻的精确 Clifford 复苏。我们同时完整刻画了单块踢动 $r$-体动力学（$V_r^{\mathrm{block}} = C^{r-1}Z \cdot H^{\otimes r}$，$T \ge 3$ 锁定普适秩-$1$ 不动点）与有限宽 $n = 3, \dots, 7$ 开链 $U_n^{\mathrm{chain}}$ 的精确算术分类（第 4 节）。

2. **相互作用多体态的体积律近似稳定子秩（第 5 节）：** 借助分支级 Cauchy–Schwarz 约化引理，我们将 Labib 与 Russo [LR26] 的有限副本平面张量稳定性内积不等式从无相互作用乘积态推广至真正纠缠的多体态，对三类物理多体波函数证明了指数级体积律下界 $\chi_\delta(|\Psi\rangle) \ge (1 - \delta^2)\, 2^{c_{\mathrm{eff}} N - O(\partial)}$：
   - **3-体 CCZ 不动点超图态与 SPT 波函数：** $\chi_\delta(|\Psi_H\rangle) \ge (1 - \delta^2)\, 2^{c_{\mathrm{CCZ}}\,\alpha_{\mathrm{ind}}(H)}$（$c_{\mathrm{CCZ}} = 0.013612$），严格证明了 2D 三角晶格的**最优诱导匹配密度 $1/5$**（$c_{\mathrm{CCZ}}N/5 \ge 0.002722\,N$）与 2D Union-Jack MBQC 晶格的**最优密度 $1/6$**（$c_{\mathrm{CCZ}}N/6 \ge 0.002268\,N$），并通过 $8$-着色在 3D Freudenthal 四面体剖分上构造出升级的**渐近下界 $\ge 1/8$**（$c_{\mathrm{CCZ}}N/8 = 0.00170150\,N$；最优性开放）；
   - **纯 2-体量子 Ising 淬火 $e^{-i\theta\sum_{\langle u, v\rangle} Z_u Z_v}|+\rangle^{\otimes N}$（无量纲耦合角 $\theta := J\tau$，零三体项、零纵场）：** 确立精确的顶点度奇偶二分律——在 $\theta = \frac{(2q+1)\pi}{8}$ 处，**周期 $3$-正则简单 2D 蜂窝晶格**确定性约化至 $|T\rangle$，得 $\chi_\delta \ge (1 - \delta^2)\, 2^{(c_T/2)N} = (1 - \delta^2)\, 2^{0.00170150\,N}$（开边界仅损 $O(\partial)$）；在 $\theta = \frac{(2q+1)\pi}{16}$ 处，利用单位上三角 $\mathbb{F}_2$-秩约化得 $\chi_\delta \ge (1 - \delta^2)\, 2^{c_{\mathrm{even}} r} \ge (1 - \delta^2)\, 2^{0.00170049\,r}$（$c_{\mathrm{even}} = -\log_2\frac{1 + 2^{-c_T}}{2} > 0.00170049$），从而在 **1D 链/环、2D 方格、3D 立方及任意 $\mathbb{Z}^D$ 超立方晶格**上给出指数 $\ge 0.00085024\,N - O(\partial)$（并对所有偶数 $L \ge 4$ 的 $L \times L$ 2D 方格环面，精确证明二部邻接矩阵的秩为 $r = L^2/2 - L$、核维数为 $L$），在 **2D 三角晶格**上给出指数 $\ge 0.00056683\,N - O(\partial)$；
   - **第 5 层级（$\mathrm{CC}T$）与一般第 $(r+2)$ 层级奇数 $\pi/4$ 超图态：** 先以显式 $7$-顶点反例推翻 $\alpha_{\mathrm{star}} \ge \alpha_{\mathrm{ind}}$（$\alpha_{\mathrm{star}} = 1 < 2 = \alpha_{\mathrm{ind}}$），随后证明**二次 Fourier 偏置定理**，揭示在 $r = 3$ 时条件独立性并非必要——任意跨块线性耦合下仍成立 $\chi_\delta \ge (1 - \delta^2)\, 2^{c_{\pi/4}\,\alpha_{\mathrm{ind}}^{\mathrm{si}}(H)} \ge (1 - \delta^2)\, 2^{0.00084999\,\alpha_{\mathrm{ind}}^{\mathrm{si}}(H)}$，从而在 1D（$1/4$）、2D 三角（$1/5$）、2D Union-Jack（$1/6$）与 3D Freudenthal（$\ge 1/8$，指数 $\ge 0.00010624\,N - O(\partial)$）四大晶格上全面确立体积律下界；同时对任意 $r \ge 2$ 独立保留一般星孤立定理与无度数奇偶限制的 $r = 2$ 数算符相互作用淬火界。

---

## 1. 引言与物理意义

刻画非 Clifford 量子复杂度（“魔性 / magic”）如何在相互作用多体动力学中增长、以及如何在高度纠缠的多体基态或淬火态中持续存在，是量子信息论与量子多体物理交叉地带的核心问题。由 Gottesman–Knill 定理，稳定子电路可在多项式时间内经典模拟，而精确电路综合代价与经典稳定子秩模拟代价均受非 Clifford 资源支配。然而，对**真正存在空间相互作用**的多体系统（而非解耦的单比特或少比特乘积态）证明严格的、随系统规模 $N$ 与演化步数 $T$ 呈广延标度的下界，长期以来一直极为困难：

1. **在相互作用 Floquet 动力学中**，局域相互作用自旋链的幺正演化 $U^T$ 原则上可能发生相消干涉、偶然的 Clifford 复苏，或者被精确重编译为远浅于朴素深度 $O(nT)$ 的电路。既有的精确综合不变量（如最小分母指数 $\operatorname{sde}_{\sqrt{2}}(R_{U^T})$，Gosset–Kliuchnikov–Mosca–Russo [GKMR14]）虽可在小尺寸（$n \le 5$）上数值求解，但此前缺乏解析手段来确定真正重叠相互作用自旋链在热力学极限 $n \to \infty$ 下的 $s_T(U_n)$。
2. **在相互作用多体波函数中**，精确稳定子秩 $\chi(|\Psi\rangle)$ 对任意微小的希尔伯特空间微扰都极为敏感。近期，Labib 与 Russo [LR26] 借助算术张量几何（ATG，[ATG26]）中的平面张量稳定性理论，首次给出了无相互作用魔性乘积态**近似稳定子秩** $\chi_\delta$ 的无条件指数下界：$\chi_\delta(|T\rangle^{\otimes k}) \ge (1 - \delta^2)\, 2^{0.003403\, k}$ 与 $\chi_\delta(|\mathrm{CCZ}\rangle^{\otimes k}) \ge (1 - \delta^2)\, 2^{0.013612\, k}$。要将这些下界推广到真正纠缠、空间耦合的多体哈密顿量——包括 $2$D/$3$D SPT 不动点超图态、零纵场纯 $2$-体量子 Ising 淬火态，以及 Clifford 层级第 $5$ 阶（$\mathrm{CC}T$）超图态——必须克服跨块纠缠与测量结果非独立性的障碍。

本文以初等且完全严格的代数与组合方法同时解决了上述两个问题：

- **第 3–4 节（精确 2-进 Floquet 复杂度）：** 将 $A = 2^{n/2} U$ 的 2-进 Newton 多边形理论（定理 1）、给出显式一致 $4/T$ 有限时间余项的**加权布尔赋值引理**（引理 1）、基于满足 $M^3 = 2N$（含 Tribonacci 特征多项式）的 $4 \times 4$ 空间转移矩阵的**时空对偶**，以及递推光锥 **Fekete 次可加性**论证结合起来，我们在三族真正重叠的 1D 相互作用 $3$-体踢动自旋链与环上精确钉死了热力学极限联合与累次 Floquet 斜率 $\lim s_T/(nT) = 2/3$（定理 2）。随后我们系统剖析了有限宽动力学：单块踢动 $r$-体团簇 $V_r^{\mathrm{block}}$ 的普适秩-$1$ 不动点锁定（定理 3），以及 $n = 3, \dots, 7$ 重叠开链 $U_n^{\mathrm{chain}}$ 的完整算术分类——呈现了 $n = 4$ 的精确 $12$ 步复苏、$n = 5, 7$ 的顶层幂零但永不复苏（含 $n = 5$ 全时间模 $8$ 周期 $6$ 证书）以及 $n = 6$ 的四块 CCZ 秩-$1$ 不动点。
- **第 5 节（体积律近似稳定子秩）：** 通过**分支级 Cauchy–Schwarz 约化引理**（引理 2），我们将 Labib–Russo 的有限副本内积不等式提升至 Pauli-$Z$ 测量后携带分支依赖魔性数 $k(b)$ 与任意分支 Clifford $C_b$ 的一般纠缠多体态，从而建立：
  - 3-体 CCZ 不动点波函数在 2D 三角晶格（$1/5$）与 2D Union-Jack 晶格（$1/6$）上的**最优诱导匹配密度**，以及 3D Freudenthal 剖分上的升级 **$1/8$** $8$-着色构造（定理 4）；
  - **纯 2-体量子 Ising 淬火** $e^{-i\theta\sum Z_u Z_v}|+\rangle^{\otimes N}$（$\theta = J\tau$）的精确顶点度奇偶二分律：在 $\theta = \frac{(2q+1)\pi}{8}$ 处覆盖 $3$-正则蜂窝晶格的确定性指数下界，在 $\theta = \frac{(2q+1)\pi}{16}$ 处经单位上三角 $\mathbb{F}_2$-秩覆盖全部 $\mathbb{Z}^D$ 超立方与 2D 三角晶格（定理 5，并附 2D 方格环面精确 $L$ 维核的完整构造证明）；
  - 面向第 5 层级 $\mathrm{CC}T$ 超图态的**二次 Fourier 偏置定理**（定理 6），完全绕开条件独立性假设、化解星孤立失效的显式 $7$-顶点反例，并独立保留一般第 $(r+2)$ 层级星孤立界与无度数限制的 $r = 2$ 数算符相互作用淬火界（定理 7）。

全文严守资源模型边界（第 6 节）：Floquet 定理通过 2-进分母约束精确（无辅助与借用辅助）Clifford+$T$ 电路综合代价，而多体波函数定理在特定离散无量纲角度及其全局 Clifford 轨道上约束对常数欧氏误差 $\delta < 1$ 稳健的近似稳定子秩 $\chi_\delta$。全部有限宽算术证书、有理区间外包、带符号模 $32$ 分支相位、$\mathbb{F}_2$-秩与晶格堆积均由纯精确 Python 程序独立机器核验（第 7 节）。

---

## 2. 预备知识、精确综合约定与姊妹篇输入

设 $V = \mathbb{F}_2^{2n}$ 配备标准辛形式 $[x, x'] = a \cdot b' + b \cdot a' \pmod 2$，其中 $x = (a, b), x' = (a', b') \in \mathbb{F}_2^n \times \mathbb{F}_2^n$。定义 $Y$-权重 $w(x) := |a \wedge b| = \sum_{q=1}^n a_q b_q \in \mathbb{Z}_{\ge 0}$、无相位 Weyl 基 $W_x := X^a Z^b$ 及厄米 Pauli 基 $H_x := i^{w(x)} W_x$。对 $n$-比特幺正算符 $U$，其 Pauli 转移矩阵（PTM，[GKMR14]）为 $4^n \times 4^n$ 实正交矩阵
$$(R_U)_{y, x} := 2^{-n} \operatorname{Tr}(H_y U H_x U^\dagger) \qquad (\text{行 } y = \text{输出},\; \text{列 } x = \text{输入}).$$
记 $\rho := \sqrt{2}$，其赋值为 $v_\rho(\rho) = 1$、$v_\rho(2) = 2$、$v_\rho(0) = \infty$（故 $v_2 = \frac{1}{2}v_\rho$）。任意精确 Clifford+$T$ 幺正算符 $U$ 在相差全局相位 $e^{i\phi}$ 意义下存在位于 $\mathbb{Z}[\zeta_8, 1/\sqrt{2}]^{2^n \times 2^n}$ 中的精确环代表元（而任意全局相位代表元 $e^{i\phi} U$ 未必具有环内元素），其对全局相位不变的 PTM $R_U$ 恒落在 $\mathbb{Z}[1/\sqrt{2}]^{4^n \times 4^n}$ 中。我们定义：
- $\mathcal{T}(U)$：在无辅助比特、无测量的 Clifford+$T$ 电路中实现某个全局相位代表元 $e^{i\phi} U$（$\phi \in \mathbb{R}$）所需的最小 $T$ 或 $T^\dagger$ 门数（若不存在此类电路则 $\mathcal{T}(U) = \infty$）；
- $\mathcal{T}_{\mathrm{borrowed}}(U) := \inf_{a \in \mathbb{Z}_{\ge 0}} \mathcal{T}(U \otimes I_{2^a})$：允许任意有限个 $a$ 根**借用辅助比特**（要求全局严格作用为 $e^{i\phi} U \otimes I_{2^a}$）的最小 $T$-门数（注意：清洁辅助电路 $V\lvert\psi, 0\rangle = U\lvert\psi\rangle\lvert 0\rangle$ 不约束正交补块，不属于 $\mathcal{T}_{\mathrm{borrowed}}$ 覆盖范围）；
- $s(U) := \operatorname{sde}_\rho(R_U) := \min\{m \in \mathbb{Z}_{\ge 0} : \rho^m R_U \in \mathbb{Z}[\rho]^{4^n \times 4^n}\}$，恒有 $\mathcal{T}_{\mathrm{borrowed}}(U) \ge s(U)$（因每个 $T$ 门至多将分母乘以 $\rho$，且 $R_{U \otimes I_{2^a}} = R_U \otimes I_{4^a}$）；
- 顶层布尔矩阵 $M_U := (\rho^{s(U)} R_U) \bmod \rho \in \mathbb{F}_2^{4^n \times 4^n}$、对应布尔函数 $f_U(x, y) := (M_U)_{y, x}$（定义在配备 $\Omega((x, y), (x', y')) := [x, x'] + [y, y']$ 的 $V \oplus V$ 上），以及**辛拉格朗日次数** $\mathfrak{d}(f_U) := \min_{\mathscr{L}\text{ 拉格朗日}} \max_{z \in V \oplus V} \deg_{\mathbb{F}_2}(f_U|_{z + \mathscr{L}})$（约定 $\deg_{\mathbb{F}_2}(0) := -\infty$）；
- 幺正稳定子零度 $\nu_{\mathrm{stab}}(U) := 2n - \log_2 \#\{x \in V : U H_x U^\dagger \in \{\pm H_y\}\}$ [JW23]。

**符号与精确综合行列式约定。** 全文中 $t$ 表示 $T$-门数，$\tau$ 表示物理连续演化时间（故无量纲 Ising 淬火角写作 $\theta := J\tau$），$T$ 表示离散 Floquet 步数，$A^T$ 表示矩阵 $T$ 次幂而 $A^{\mathsf t}$ 表示矩阵转置，所有对数均以 $2$ 为底。本文严格区分重叠 1D $3$-体踢动链/环 $U_n^{\mathrm{chain}}, U_n^{\mathrm{ring}}$ 与单块 $r$-体踢动 $V_r^{\mathrm{block}} = C^{r-1}Z \cdot H^{\otimes r}$，并区分 $4 \times 4$ 空间转移矩阵 $M$（第 3.3 节）与单步顶层布尔 PTM $M_{\mathrm{top}}$（第 4.2 节）。凡断言无辅助精确 Clifford+$T$ 实现的存在性，均对 $\mathbb{Z}[\zeta_8, 1/\sqrt{2}]^{2^n \times 2^n}$ 中的精确环代表元应用 Giles–Selinger 行列式判据（[GS13]，推论 2）：允许行列式为 $\zeta_8^k$（$n=1$）、$i^k$（$n=2$）、$\pm 1$（$n=3$）与 $+1$（$n \ge 4$）。

**仅在第 4 节与第 5.2 节引用的姊妹篇输入。** 第 3 节不依赖姊妹篇 II [CRG-II]（仅以 Giles–Selinger [GS13] 判定无辅助精确综合行列式可行性，并以标准 $7$-$T$ $\mathrm{CCZ}$ 综合给出构造性上界）；第 5 节（除第 5.2 节末尾的小贴片注记外）仅依赖引用的 Labib–Russo [LR26] 有限副本内积不等式而不依赖姊妹篇 II。针对第 4 节不动点的多副本增强 $T$-门下界与第 5.2 节小型 2D SPT 贴片精确综合 $T$-门下界，我们引用已在姊妹篇 II [CRG-II] 中完整证明的两组结论：
- *（姊妹篇 II，定理 1、定理 2 与命题 1）：* 对任意满足 $\mathfrak{d}(f_U) > 0$ 的 Clifford+$T$ 幺正算符 $U$，有 $\mathcal{T}_{\mathrm{borrowed}}(U) \ge s(U) + \mathfrak{d}(f_U) + 1$；此外，对任意 $r_1, \dots, r_m \ge 3$ 与 $F^{(r)}(a, c) := \mathbf{1}_{a \ne 0}\,\mathbf{1}_{a \cdot c = 0}$（位于 $\mathbb{F}_2^{2r}$ 上），乘积函数 $F_m = \prod_{i=1}^m F^{(r_i)}(a_i, c_i)$ 满足 $\mathfrak{d}(F_m) = m$。
- *（姊妹篇 II，定理 3）：* 对任意代数正规形次数**精确等于 $3$**（$\deg_{\mathbb{F}_2}(g) = 3$）的对角布尔相位幺正算符 $U = \operatorname{diag}((-1)^{g(x)})$，均有 $\mathcal{T}_{\mathrm{borrowed}}(U) \ge \nu_{\mathrm{stab}}(U) + 3$。

---

## 3. 精确 2-进 Floquet 复杂度与热力学极限斜率律

### 3.1 精确 Newton 多边形斜率定理与复苏二分律

考虑任意踢动实符号对角幺正算符 $U = D_g H^{\otimes n} = A / 2^{n/2}$，其中 $g : \mathbb{F}_2^n \to \mathbb{F}_2$ 为布尔相位多项式，$A_{x, y} = (-1)^{g(x) + x \cdot y} \in \{\pm 1\}^{2^n \times 2^n}$。记其特征多项式为 $\det(xI - A) = \sum_{j=0}^{2^n} c_j x^{2^n - j} \in \mathbb{Z}[x]$，定义最小 2-进 Newton 多边形斜率
$$\beta := \min_{\substack{j > 0 \\ c_j \ne 0}} \frac{v_2(c_j)}{j}.$$

**定理 1（零 $O(1)$ 损失 2-进下界、渐近斜率与复苏二分律）。**  
对任意离散 Floquet 步数 $T \ge 1$：
1. *（精确零 $O(1)$ 下界）*
   $$\mathcal{T}_{\mathrm{borrowed}}(U^T) \ge s_T(U) := \operatorname{sde}_\rho(R_{U^T}) \ge 2(n - 2\beta)T.$$
2. *（渐近斜率）* $s_T(U) = (2n - 4\beta)T + O_n(1)$，且满足单步上界窗口 $s_T(U) \le s_1(U)\, T$。
3. *（复苏二分律）* $2n - 4\beta = 0 \iff$ 存在 $m \ge 1$ 使 $U^m \in \{\pm I\}$（精确有限阶通道恒等复苏）；反之，若 $2n - 4\beta > 0$，则对**所有** $T \ge 1$ 禁止精确 Clifford 复苏，且迫使 $T$-门数永久线性增长。
4. *（迹证书）* 对任意整数 $r \ge 1$，$\beta \le v_2(\operatorname{Tr} A^r) / r$。

*证明。* 因 $A A^{\mathsf t} = 2^n I$，$A$ 为实正规矩阵，其在 $\mathbb{Q}$ 上的极小多项式无重根；因此 $A$ 在某个有限 Galois 扩域 $K / \mathbb{Q}$ 上可对角化，取 $K$ 同时包含 $\rho$、$i$、$A$ 的全部特征值及一组选定的对角化特征基，并在 $K$ 上任选并固定 $v_2$ 的一个延拓。由 Newton 多边形理论，$\beta = \min_j v_2(\lambda_j)$，其中 $\lambda_j \in \mathcal{O}_K$ 取遍 $A$ 的全部代数整数特征值。因 $U$ 实正交，向量化在 $K$ 上将 $R_{U^T}$ 相似变换至 $(A^T \otimes A^T)/2^{nT}$，故取最小赋值特征值 $\lambda_*$（$v_2(\lambda_*) = \beta$），$\mu_* := \lambda_*^{2T}/2^{nT}$ 为 $R_{U^T}$ 的特征值。由 $s = s_T(U)$ 的定义，矩阵 $B := \rho^s R_{U^T}$ 的元素均属 $\mathbb{Z}[\rho]$，故其特征值 $\rho^s \mu_*$ 为代数整数，满足 $v_2(\rho^s \mu_*) = \frac{s}{2} + 2\beta T - nT \ge 0$，即得（1）且**无任何 $O(1)$ 损失**（又 $R_{U^T \otimes I} = R_{U^T} \otimes I$ 在借用辅助下保持 $s_T$ 不变）。

对于（2）的上界，固定对角化矩阵 $P \in \mathrm{GL}_{2^n}(K)$（$A = P \Lambda P^{-1}$）；$K$ 上固定的相似变换与 Pauli 基变换矩阵控制着最小元素赋值：$\min_{x, y} v_2((R_{U^T})_{y, x}) \ge (2\beta - n)T - C_n$（其中常数 $C_n$ 仅依赖于固定基变换），故 $s_T \le (2n - 4\beta)T + O_n(1)$，而 $\operatorname{sde}_\rho$ 的次可加性直接给出 $s_T \le s_1 T$。若 $2n - 4\beta = 0$，则有理二进矩阵 $R_{U^T}$ 的 2-进分母有界且元素绝对值 $\le 1$，仅有有限多种可能，必存在 $m \ge 1$ 使 $R_{U^m} = I$，即 $U^m \in \{\pm I\}$；反之正斜率排除了 Clifford 复苏，因 $n$-比特 Clifford PTM 群为有限群。最后，由 $\operatorname{Tr}(A^r) = \sum_j \lambda_j^r$ 与超度量不等式即得 $v_2(\operatorname{Tr} A^r) \ge \min_j v_2(\lambda_j^r) = r\beta$。$\square$

### 3.2 加权布尔赋值界与一致 $4/T$ 有限时间余项

定理 1（2）中的余项 $O_n(1)$ 依赖 $A$ 的对角化基，从而可能随系统尺寸 $n$ 变化。以下引理消除了未指定的对角化常数，给出显式有限时间上界——并在 $\beta = W$ 时给出关于 $n$ 一致的归一化余项界 $4/T$。

**引理 1（$\beta$ 的加权布尔赋值下界与一致有限时间余项）。**  
设 $U = D_g H^{\otimes n} = A / 2^{n/2}$ 为任意踢动实符号对角幺正算符，其布尔相位多项式的代数正规形写为 $g(x) = \sum_{e \in \mathcal{E}} \prod_{i \in e} x_i \pmod 2$（允许混合单项式次数）。若存在实格点权重 $w_1, \dots, w_n \in [0, 1/2]$ 满足
$$\sum_{i \in e} w_i \le 1 \qquad \text{对每个单项式 } e \in \mathcal{E}$$
（所有次数 $\le 2$ 的单项式自动满足此条件），记 $W := \sum_{i=1}^n w_i$。则：
1. 对任意整数 $T \ge 1$ 及任意 $x, y \in \mathbb{F}_2^n$，
   $$v_2\!\left((A^T)_{x, y}\right) \ge \lceil (T - 1) W \rceil.$$
2. 从而 $\beta \ge W$，且渐近 2-进 Floquet 斜率满足 $\lim_{T \to \infty} s_T(U)/T = 2n - 4\beta \le 2n - 4W$。
3. *（一致有限时间上界）* 对任意整数 $T \ge 1$（不含任何未定对角化常数），
   $$s_T(U) \le 2n(T + 1) - 4\lceil (T - 1) W \rceil.$$
   特别地，凡有 $\beta = W$ 时，
   $$0 \le s_T(U) - (2n - 4W)T \le 2n + 4W \le 4n \qquad \Longrightarrow \qquad 0 \le \frac{s_T(U)}{n T} - \frac{2n - 4W}{n} \le \frac{4}{T}.$$

*证明。* $T = 1$ 情形显然，因为 $(A)_{x, y} = \pm 1$ 具有 $v_2 = 0$。对 $T \ge 2$，展开路径和
$$(A^T)_{x_0, x_T} = \sum_{x^{(1)}, \dots, x^{(T-1)} \in \mathbb{F}_2^n} (-1)^{g(x^{(0)}) + \sum_{\tau=1}^{T-1} g(x^{(\tau)}) + \sum_{\tau=0}^{T-1} x^{(\tau)} \cdot x^{(\tau+1)}},$$
其中端点 $x^{(0)} = x_0, x^{(T)} = x_T$ 固定，共有 $N_{\mathrm{int}} := n(T - 1)$ 个自由二值求和变量 $y_{i, \tau} = x_i^{(\tau)}$（$i \in [n], 1 \le \tau \le T - 1$）。赋予每个自由变量权重 $w(y_{i, \tau}) := w_i \in [0, 1/2]$，则全部自由变量总权重为 $(T - 1)W$。提走固定符号 $(-1)^{g(x^{(0)})}$ 后，指数中剩余的每个单项式要么是空间单项式 $m_e^{(\tau)} = \prod_{i \in e} y_{i, \tau}$（自由变量总权重 $\sum_{i \in e} w_i \le 1$），要么是时间二次/边界单项式 $x_i^{(\tau)} x_i^{(\tau+1)}$（自由变量总权重至多 $2w_i \le 1$；固定端点只会减少变量或令其为零）。对每个取值后的单项式套用精确整数恒等式 $(-1)^m = 1 - 2m$，可按激活单项式子集 $\mathcal{S}$ 展开：
$$(A^T)_{x_0, x_T} = (-1)^{g(x^{(0)})} \sum_{\mathcal{S}} (-2)^{|\mathcal{S}|} \sum_{y \in \{0, 1\}^{N_{\mathrm{int}}}} \prod_{m \in \mathcal{S}} m(y).$$
对任意大小 $j = |\mathcal{S}|$、自由变量并集 $U(\mathcal{S})$ 大小为 $u = |U(\mathcal{S})|$ 的子集 $\mathcal{S}$，由布尔幂等律 $\prod_{m \in \mathcal{S}} m(y)$ 化简为 $U(\mathcal{S})$ 上变量的乘积（乘以若干固定边界位），因此内层求和若有任一固定边界因子为 $0$ 则等于 $0$，否则等于 $2^{N_{\mathrm{int}} - u}$。于是每一项都是 $2^{j + N_{\mathrm{int}} - u}$ 的整数倍。由权重在 $U(\mathcal{S})$ 上的非负次可加性，
$$\sum_{v \in U(\mathcal{S})} w(v) \le \sum_{m \in \mathcal{S}} w(m) \le j,$$
而每个未被覆盖的变量 $v \notin U(\mathcal{S})$ 满足 $w(v) \le 1/2 \le 1$，故 $\sum_{v \notin U(\mathcal{S})} w(v) \le N_{\mathrm{int}} - u$。两式相加得 $j + N_{\mathrm{int}} - u \ge (T - 1)W$。因 $(A^T)_{x_0, x_T} \in \mathbb{Z}$，遂有 $v_2((A^T)_{x_0, x_T}) \ge \lceil (T - 1)W \rceil$，证毕（1）。

对（2），取 $A$ 的特征值 $\lambda_* \in K$ 使 $v_2(\lambda_*) = \beta$ 并取非零特征向量 $z \in K^{2^n}$。选 $x_0 \in \mathbb{F}_2^n$ 达到 $\min_x v_2(z_x) < \infty$ 并令 $\tilde{z} := z_{x_0}^{-1} z \in K^{2^n}$，使 $\tilde{z}_{x_0} = 1$（$v_2(\tilde{z}_{x_0}) = 0$）且处处 $v_2(\tilde{z}_x) \ge 0$。由 $\lambda_*^T = \lambda_*^T \tilde{z}_{x_0} = \sum_y (A^T)_{x_0, y} \tilde{z}_y$ 及超度量不等式，
$$T\beta = v_2(\lambda_*^T) \ge \min_y \bigl(v_2((A^T)_{x_0, y}) + v_2(\tilde{z}_y)\bigr) \ge (T - 1)W \qquad (\forall\, T \ge 1).$$
同除以 $T$ 并令 $T \to \infty$ 即得 $\beta \ge W$。

对（3），每个 PTM 元素可写为 $(R_{U^T})_{y, x} = 2^{-n(T+1)} \operatorname{Tr}\bigl(H_y A^T H_x (A^T)^{\mathsf t}\bigr)$，它是 $2^{-n(T+1)}$ 乘以若干“$A^T$ 的两个元素之积”的高斯整数线性组合。由（1），每个此类乘积的 $v_2 \ge 2\lceil (T - 1)W \rceil$，故 $v_2((R_{U^T})_{y, x}) \ge 2\lceil (T - 1)W \rceil - n(T + 1)$。乘以 $-2$ 得 $s_T(U) \le 2n(T + 1) - 4\lceil (T - 1)W \rceil$。当 $\beta = W$ 时，结合定理 1（1）（$s_T \ge (2n - 4W)T$）即得 $0 \le s_T - (2n - 4W)T \le 2n + 4W \le 4n$（因 $W \le n/2$）。$\square$

### 3.3 时空对偶、空间转移矩阵与精确热力学极限 Floquet 斜率律

定义局域数算符 $n_j := |1\rangle\langle 1|_j$，考虑在 $J\tau/\hbar = \pi$ 处踢动的真正重叠 1D $3$-体哈密顿量 $H = J \sum_j n_j n_{j+1} n_{j+2}$：
- **开链（$n \ge 3$）：** $U_n^{\mathrm{chain}} = \bigl(\prod_{j=1}^{n-2} \mathrm{CCZ}_{j, j+1, j+2}\bigr) H^{\otimes n} = A_n^{\mathrm{chain}} / 2^{n/2}$；
- **周期环（$n \ge 3$）：** $U_n^{\mathrm{ring}} = \bigl(\prod_{j=1}^{n} \mathrm{CCZ}_{j, j+1, j+2}\bigr) H^{\otimes n} = A_n^{\mathrm{ring}} / 2^{n/2}$（指标模 $n$；在 $n = 3$ 处三个相同 $\mathrm{CCZ}$ 因子约化为单个 $\mathrm{CCZ}$）。

所有 $U_n^{\mathrm{chain}}$ 与 $U_n^{\mathrm{ring}}$（$n \ge 3$）均存在**无辅助**精确 Clifford+$T$ 实现（$n = 3$ 时 $\det = -1$ 为 Giles–Selinger [GS13] 所允许；$n \ge 4$ 时每个嵌入 $\mathrm{CCZ}$ 含 $2^{n-3}$ 个负号且 $\det(H^{\otimes n}) = +1$，故 $\det = +1$）。将引理 1 与对 $\operatorname{Tr}(A_n) = \sum_{x \in \mathbb{F}_2^n} (-1)^{g(x) + |x|}$ 施行的**时空对偶**相结合，我们精确钉死了三族无穷相互作用自旋系统的热力学极限 2-进 Floquet 斜率：

**定理 2（精确热力学极限 Floquet 斜率律——开链与周期环）。**  
对踢动相互作用 1D $3$-体链，定义 $4 \times 4$ 空间转移矩阵与边界向量
$$M := \begin{pmatrix} 1 & -1 & 0 & 0 \\ 0 & 0 & 1 & -1 \\ 1 & -1 & 0 & 0 \\ 0 & 0 & 1 & 1 \end{pmatrix}, \qquad N := \begin{pmatrix} 0 & 0 & 0 & 1 \\ 0 & 0 & -1 & 0 \\ 0 & 0 & 0 & 1 \\ 1 & -1 & 0 & 1 \end{pmatrix}, \qquad v := (1, -1, -1, 1).$$
则 $\operatorname{Tr}(A_n^{\mathrm{chain}}) = v M^{n-2} \mathbf{1}$ 且 $\operatorname{Tr}(A_n^{\mathrm{ring}}) = \operatorname{Tr}(M^n)$，满足精确矩阵恒等式 $M^3 = 2N$、$M\mathbf{1} = 2e_4$、特征多项式 $\det(xI - M) = x(x^3 - 2x^2 + 2x - 2)$（其三次因子为 $2$-Eisenstein 多项式），以及 Tribonacci 特征多项式 $\det(xI - N) = x(x^3 - x^2 - x - 1) \equiv x(x+1)^3 \pmod 2$。由此推出：
1. **长度 $n = 3k$ 的开链（$\forall\, k \ge 1, T \ge 1$）：** 精确 $\beta = k$，具有一致有限时间窗口
   $$\frac{2}{3} n T \le s_T(U_{3k}^{\mathrm{chain}}) \le \frac{2}{3} n T + \frac{10}{3} n \qquad\text{且}\qquad \frac{2}{3} n T \le \mathcal{T}_{\mathrm{borrowed}}\!\left((U_{3k}^{\mathrm{chain}})^T\right) \le 7(n - 2)T.$$
2. **长度 $n = 3k$ 的周期环（$\forall\, k \ge 1, T \ge 1$）：** 精确 $\beta = k$，具有一致有限时间窗口
   $$\frac{2}{3} n T \le s_T(U_{3k}^{\mathrm{ring}}) \le \frac{2}{3} n T + \frac{10}{3} n \qquad\text{且}\qquad \frac{2}{3} n T \le \mathcal{T}_{\mathrm{borrowed}}\!\left((U_{3k}^{\mathrm{ring}})^T\right) \le 7 n T.$$
3. **长度 $n \equiv 5 \pmod 6$ 的开链（$n = 3k + 2$，$k \ge 1$ 为奇数，$\forall\, T \ge 1$）：** 精确 $\beta = k + 1 = (n + 1)/3$，具有一致有限时间窗口
   $$\frac{2n - 4}{3}\, T \le s_T(U_n^{\mathrm{chain}}) \le \frac{2n - 4}{3}\, T + \frac{10n + 4}{3} \qquad\text{且}\qquad \frac{2n - 4}{3}\, T \le \mathcal{T}_{\mathrm{borrowed}}\!\left((U_n^{\mathrm{chain}})^T\right) \le 7(n - 2)T.$$
4. **对所有 $n \ge 3$ 的普适斜率天花板：** $\lim_{T \to \infty} s_T(U_n^{\mathrm{ring}})/T \le \frac{2}{3}n$；而在开链上按 $n \equiv 0, 1, 2 \pmod 3$ 分别有 $\lim_{T \to \infty} s_T(U_n^{\mathrm{chain}})/T \le \frac{2}{3}n$、$\frac{2n - 2}{3}$、$\frac{2n - 4}{3}$（在 $n = 7$ 处紧致达到，$\beta = 5/2$，精确斜率 $= 4$）。

在上述全部三族无穷系统（1）–（3）中，$U_n^{\mathrm{chain}}$（及 $U_n^{\mathrm{ring}}$）均为无穷阶算符、对任意 $T \ge 1$ **永不**发生精确 Clifford 复苏、均存在无辅助精确 Clifford+$T$ 实现，并且——将一致 $4/T$ 余项界与下文的递推边界缺陷 Fekete 次可加性证明相结合——同时满足沿任意序列 $(n, T) \to (\infty, \infty)$ 的**联合收敛**以及**两种累次极限**：
$$\lim_{n, T \to \infty} \frac{s_T(U_n^{\mathrm{chain}})}{n T} = \lim_{T \to \infty}\lim_{n \to \infty} \frac{s_T(U_n^{\mathrm{chain}})}{n T} = \lim_{n \to \infty}\lim_{T \to \infty} \frac{s_T(U_n^{\mathrm{chain}})}{n T} = \frac{2}{3} \quad (n = 3k \text{ 或 } n \equiv 5 \bmod 6),$$
$$\lim_{k, T \to \infty} \frac{s_T(U_{3k}^{\mathrm{ring}})}{(3k) T} = \lim_{T \to \infty}\lim_{k \to \infty} \frac{s_T(U_{3k}^{\mathrm{ring}})}{(3k) T} = \lim_{k \to \infty}\lim_{T \to \infty} \frac{s_T(U_{3k}^{\mathrm{ring}})}{(3k) T} = \frac{2}{3},$$
从而沿这些系统族将热力学每格点每周期 $T$-门密度的上下极限严格约束在 $\frac{2}{3} \le \liminf \frac{\mathcal{T}_{\mathrm{borrowed}}}{nT} \le \limsup \frac{\mathcal{T}_{\mathrm{borrowed}}}{nT} \le 7$ 内（对完整的 $n \equiv 5 \pmod 6$ 族，长时间分母密度为 $\lim_{T \to \infty} s_T(U_n^{\mathrm{chain}})/(nT) = \frac{2}{3} - \frac{4}{3n}$，在 $n = 5$ 处等于 $2/5$ 并随 $n \to \infty$ 趋于 $2/3$）。

*证明。* 以连续自旋对 $(x_{j-1}, x_j) \in \{(0, 0), (0, 1), (1, 0), (1, 1)\}$ 标记空间转移态，向 $(a, b)$ 拼接 $x_{j+1} = c$ 会将 $(-1)^{g(x) + |x|}$ 乘以 $(-1)^{abc + c}$，即精确给出矩阵 $M$。从格点 $(x_1, x_2)$ 出发配边界权重 $v_{(a, b)} = (-1)^{a+b}$ 得 $\operatorname{Tr}(A_n^{\mathrm{chain}}) = v M^{n-2} \mathbf{1}$，闭合边界则得 $\operatorname{Tr}(A_n^{\mathrm{ring}}) = \operatorname{Tr}(M^n)$（带标号转移闭路与带标号自旋构型一一对应，无须除以循环移位因子）。直接矩阵乘法验证 $M^3 = 2N$ 与 $M\mathbf{1} = (0, 0, 0, 2)^{\mathsf t} = 2e_4$。

- *经空间迹给出 $\beta$ 的上界（定理 1（4））：*
  - **（1）开链 $n = 3k$：** $\operatorname{Tr}(A_{3k}^{\mathrm{chain}}) = v (M^3)^{k-1} (M\mathbf{1}) = 2^k (v N^{k-1})_4$。模 $2$ 下 $v \equiv (1, 1, 1, 1)$ 且 $(1, 1, 1, 1) N \equiv (1, 1, 1, 1) \pmod 2$，故对一切 $k \ge 1$ 均有 $(v N^{k-1})_4$ 为奇数，得 $v_2(\operatorname{Tr} A_{3k}^{\mathrm{chain}}) = k \implies \beta \le k$。
  - **（2）周期环 $n = 3k$：** $\operatorname{Tr}(A_{3k}^{\mathrm{ring}}) = 2^k \operatorname{Tr}(N^k)$。对 $\det(xI - N) = x(x^3 - x^2 - x - 1)$ 应用 Cayley–Hamilton 定理，迹序列 $t_k := \operatorname{Tr}(N^k)$ 满足递推 $t_k = t_{k-1} + t_{k-2} + t_{k-3}$（$k \ge 4$）且初值 $(t_1, t_2, t_3) = (1, 3, 7) \equiv (1, 1, 1) \pmod 2$，故对一切 $k \ge 1$ 均有 $t_k \equiv 1 \pmod 2$，得 $v_2(\operatorname{Tr} A_{3k}^{\mathrm{ring}}) = k \implies \beta \le k$。
  - **（3）开链 $n = 3k + 2$（$k$ 为奇数）：** $\operatorname{Tr}(A_{3k+2}^{\mathrm{chain}}) = 2^k (v N^k) \cdot \mathbf{1}$。计算 $v N^k \bmod 8$ 得到自 $k = 0$ 起周期为 $8$ 的纯周期轨道，其分量和模 $8$ 依次为 `0, 2, 4, 6, 4, 6, 0, 2`（`verify_thermodynamic_floquet.py`）。对一切奇数 $k$，分量和均 $\equiv 2 \pmod 4$，故 $v_2(\operatorname{Tr} A_{3k+2}^{\mathrm{chain}}) = k + 1 \implies \beta \le k + 1$。

- *经引理 1 给出匹配的 $\beta$ 下界与一致上界：*
  - 在**任意** $n \ge 3$ 开链上，取重复格点权重 $w_j = 1/2$（$j \equiv 1, 2 \pmod 3$）与 $w_j = 0$（$j \equiv 0 \pmod 3$）。每个相邻三元组 $\{j, j+1, j+2\}$ 恰含模 $3$ 的三个剩余类各一，权重和为 $1/2 + 1/2 + 0 = 1 \le 1$。于是 $n = 3k$ 时 $W = k$，$n = 3k + 1$ 时 $W = k + 1/2$，$n = 3k + 2$ 时 $W = k + 1$。
  - 在**任意** $n \ge 3$ 周期环上，取均匀权重 $w_j = 1/3 \in [0, 1/2]$，每个三元组权重和均为 $1$，且 $W = n/3$。

  由引理 1（2）立得对一切 $n \ge 3$ 均有 $\beta \ge W$，普适证毕（4），且在三族无穷系统（1）–（3）上与迹上界**精确相等**（$\beta = W$）。联合定理 1（1）与引理 1（3）（当 $W = n/3$ 时 $2n + 4W = \frac{10}{3}n$；当 $W = \frac{n+1}{3}$ 时 $2n + 4\frac{n+1}{3} = \frac{10n + 4}{3}$），即得一致有限时间窗口 $0 \le \frac{s_T}{nT} - \frac{2}{3} \le \frac{4}{T}$（$n = 3k$）与 $\bigl|\frac{s_T}{nT} - \frac{2}{3}\bigr| \le \frac{4}{T} + \frac{4}{3n}$（$n \equiv 5 \pmod 6$），证毕沿任意 $(n, T) \to (\infty, \infty)$ 序列的**联合收敛**与先 $T$ 后 $n$ 的累次极限。

- *经递推光锥 Fekete 次可加性确立固定 $T$ 空间极限：* 按空相互作用（$H^{\otimes n}$，$s_T = 0$）将 $U_n^{\mathrm{chain}}$ 延拓至 $n = 1, 2$，令 $a_n := s_T(U_n^{\mathrm{chain}})$。在空间切口处把长度为 $m + n$ 的开链切开，耦合单步写为 $A = D B$，其中 $B := U_m^{\mathrm{chain}} \otimes U_n^{\mathrm{chain}}$ 为断开单步，$D$ 为至多两个被删去的边界 $\mathrm{CCZ}$ 门之积。令 $E_j := A^j B^{-j}$（$E_0 = I$），满足精确递推 $E_{j+1} = D B E_j B^\dagger$：归纳可知 $E_j$ 仅支承在切口周围 $O(j)$ 个格点邻域内，故 $B$ 在该因果光锥之外的全部门在 $B E_j B^\dagger$ 中精确抵消，由 $E_j$ 推进到 $E_{j+1}$ 至多增加 $O(j + 1)$ 个局域门，因此对一切 $m, n$ 一致有 $\mathcal{T}(E_T) \le C_T = O(T^2)$。由 $\operatorname{sde}_\rho$ 对矩阵乘法的次可加性（$s(XY) \le s(X) + s(Y)$）、张量可加性（$s(X \otimes Y) = s(X) + s(Y)$，直接源于 $R_{X \otimes Y} = R_X \otimes R_Y$ 以及 $\rho$ 在唯一分解整环 $\mathbb{Z}[\rho]$ 中的素性）与求逆不变性（$R_{U^\dagger} = R_U^{\mathsf t}$），得 $|a_{m+n} - a_m - a_n| \le C_T$；故 $a_n + C_T$ 次可加，由 Fekete 引理对每个固定 $T \ge 1$ 存在空间极限 $\ell_T := \lim_{n \to \infty} s_T(U_n^{\mathrm{chain}})/n$。将开链闭合成环服从同一递推且至多改变 $s_T$ 不超过 $C_T$，故 $U_n^{\mathrm{ring}}$ 具有相同的固定 $T$ 空间极限 $\ell_T$；再结合一致 $4/T$ 估计即迫使 $\lim_{T \to \infty} \ell_T / T = 2/3$，从而同时确立两种累次极限。每个 $\mathrm{CCZ}$ 用 $7$ 个 $T$ 门综合即得构造性上界。$\square$

**注记 1（开放前沿）。** 引理 1 对所有 $n \ge 3$ 钉死了精确渐近斜率天花板（开链 $\frac{2n}{3}, \frac{2n-2}{3}, \frac{2n-4}{3}$，周期环 $\frac{2n}{3}$），定理 2 在所有 $n = 3k$（开链与周期环）与 $n \equiv 5 \pmod 6$（开链）上证明了紧致性。对 $n \equiv 1 \pmod 3$ 与 $n \equiv 2 \pmod 6$，$T = 1$ 的迹可能出现额外相消（$n = 4$ 在 $(U_4^{\mathrm{chain}})^{12} = I$ 处真正复苏，而 $n = 7$ 在 $\beta = 5/2$、斜率 $= 4$ 处紧贴天花板）。对所有不复苏的 $n \ge 7$ 是否均达到匹配斜率下界仍是开放问题。

---

## 4. 单块踢动普适不动点与有限宽算术分类

### 4.1 单块踢动 $r$-体动力学的普适秩-$1$ 不动点

在考察有限宽重叠链之前，我们先对孤立的踢动 $r$-体团簇 $V_r^{\mathrm{block}} := C^{r-1}Z \cdot H^{\otimes r}$（$r \ge 3$）建立全 $r$、全 $T$ 精确不动点定理。

**定理 3（单块踢动 $r$-体弹道增长与秩-$1$ 幂等不动点）。**  
设 $V_r^{\mathrm{block}} := C^{r-1}Z \cdot H^{\otimes r}$（$r \ge 3$）。则对一切 $T \ge 1$：
1. $s_T(V_r^{\mathrm{block}}) = 2(r - 2)T$（零相消全速弹道增长；从而 $\beta = 1$，恰好与引理 1 取均匀权重 $w_i = 1/r$ 所得下界 $W = 1$ 及迹上界 $|\operatorname{Tr} A| = 2 \implies \beta \le 1$ 吻合）。
2. 在 $T = 2$ 时，$f_{(V_r^{\mathrm{block}})^2}(a, b; a', b') = (M_{(V_r^{\mathrm{block}})^2})_{(a', b'), (a, b)} = F^{(r)}(b, a + a') F^{(r)}(a', b' + b)$ 经保 $\Omega$ 的对称块切变 $(a, b') \mapsto (a + a', b' + b)$ 辛等价于 $F^{(r)} \cdot F^{(r)}$，故 $\mathfrak{d}(f_{(V_r^{\mathrm{block}})^2}) = 2$。
3. 对一切 $T \ge 3$，顶层精确锁定于秩-$1$ 非线性幂等元
   $$f_{(V_r^{\mathrm{block}})^T}(a, b; a', b') = F^{(r)}(a', b') \cdot F^{(r)}(b, a),$$
   给出 $\mathfrak{d}(f_{(V_r^{\mathrm{block}})^T}) = 2$；并由姊妹篇 II [CRG-II]（定理 1–2 与命题 1），对 $m \ge 1$ 个并行团簇（凡 $r = 3$、$T$ 为偶数或 $m \ge 2$ 时均无辅助可实现；仅当 $r \ge 4$、$T$ 为奇数且 $m = 1$ 时需 $1$ 根借用辅助——事实上，若 $U$ 与 $zU$ 均为 $\mathbb{Z}[\zeta_8, 1/\sqrt{2}]$ 上取值的幺正矩阵，则 $zI = (zU)U^\dagger$ 亦落在该环中从而 $z \in \mathbb{Q}(\zeta_8)$，在宽度 $r \ge 4$ 上修正 $\det = -1$ 需要 $z^{2^r} = -1$ 即本原 $2^{r+1}$ 次单位根，这在 $\mathbb{Q}(\zeta_8)$ 中不可能，而张量并入 $1$ 个恒等比特即可使行列式平方为 $+1$）：
   $$\mathcal{T}_{\mathrm{borrowed}}\!\left(\bigl((V_r^{\mathrm{block}})^T\bigr)^{\otimes m}\right) \ge 2(r - 2)Tm + 2m + 1 \qquad (\forall\, r \ge 3,\; T \ge 2,\; m \ge 1).$$
   （$T = 1$ 时由姊妹篇 II [CRG-II] 得 $\mathcal{T}_{\mathrm{borrowed}}((V_r^{\mathrm{block}})^{\otimes m}) \ge 2(r - 2)m + m + 1$。）

*证明。* 记 $F(u, v) := F^{(r)}(u, v) = \mathbf{1}_{u \ne 0}\,\mathbf{1}_{u \cdot v = 0}$。在 $T = 1$ 时，$H^{\otimes r}$ 交换 $(a, b) \mapsto (b, a)$（符号 $(-1)^{a \cdot b}$ 在模 $\rho$ 下无关），而 $C^{r-1}Z$ 满足 $s_1 = 2(r - 2)$ 且顶层为 $\mathbf{1}_{a' = a} F(a, b + b')$，故单步顶层矩阵 $M_1 := (\rho^{s_1} R_{V_r^{\mathrm{block}}}) \bmod \rho$ 的 $(a', b'; a, b)$ 元等于 $1$ 当且仅当 $a' = b$ 且 $F(b, a + b') = 1$。

- **$T = 2$ 显式乘积：** 计算 $M_1^2$ 需对满足 $u = b$、$a' = v$、$F(b, a + v) = 1$ 与 $F(v, u + b') = 1$ 的中间指标 $(u, v)$ 求和，故唯一候选为 $(u, v) = (b, a')$，得 $(M_1^2)_{(a', b'), (a, b)} = F(b, a + a') F(a', b' + b)$（作为矩阵/布尔函数非零，例如取相异坐标单位向量 $b = u_1,\; a' = u_2,\; a = b' = 0$，由 $u_1 \cdot u_2 = 0$ 得 $F(u_1, u_2) F(u_2, u_1) = 1$）。施行切变 $(a, b') \mapsto (a + a', b' + b)$（保持端点辛形式 $\Omega((a,b;a',b'),(\tilde a,\tilde b;\tilde a',\tilde b')) = (a\cdot\tilde b + b\cdot\tilde a) + (a'\cdot\tilde b' + b'\cdot\tilde a')$）即可解耦为两个独立块 $F(b, a) F(a', b')$，故 $\mathfrak{d}(f_{(V_r^{\mathrm{block}})^2}) = 2$。
- **$T = 3$ 显式乘积与幂等性（$T \ge 3$）：** 计算 $M_1^3 = M_1 \cdot M_1^2$ 时固定 $b, a' \ne 0$，对所有满足 $b \cdot u = b \cdot a$、$a' \cdot u = a' \cdot b'$ 及 $(b + a') \cdot u = 0$ 的非零向量 $u \in \mathbb{F}_2^r \setminus \{0\}$ 求和（$b = a'$ 时同样成立）。若 $b \cdot a \ne a' \cdot b'$，前两式相加与第三式矛盾（$0$ 解）；若 $b \cdot a = a' \cdot b' = 1$，方程切出避开原点的维数 $\ge r - 2 \ge 1$ 的仿射子空间（偶个解 $\equiv 0 \pmod 2$）；若 $b \cdot a = a' \cdot b' = 0$，方程切出维数 $\ge r - 2 \ge 1$ 的线性子空间挖去原点，解数为奇数 $2^{\ge r-2} - 1 \equiv 1 \pmod 2$。故 $M_1^3 = F(a', b') F(b, a)$（秩 $1$）。再乘一次 $M_1$ 相当于对与 $b$ 正交的 $2^{r-1} - 1 \equiv 1 \pmod 2$ 个非零向量求和，从而对一切 $T \ge 3$ 保持 $M_1^T = M_1^3 \ne 0$。
- **非零性直接蕴含精确分母增长：** 因 $\mathbb{Z}[\rho]$ 中 $\rho^{T s_1} R_{(V_r^{\mathrm{block}})^T} = (\rho^{s_1} R_{V_r^{\mathrm{block}}})^T \equiv M_1^T \not\equiv 0 \pmod{\rho}$，至少存在一个赋值为 $0$ 的元素，杜绝任何分母约分，证毕 $s_T(V_r^{\mathrm{block}}) = T s_1 = 2(r - 2)T$（由定理 1（2）得 $\beta = 1$）及 $f_{(V_r^{\mathrm{block}})^T} = M_1^T$（$\forall T \ge 1$）。最后套用姊妹篇 II 的拉格朗日次数定理即完证。$\square$

### 4.2 重叠 1D $3$-体开链（$n = 3, \dots, 7$）的精确算术分类

精确整数 PTM 与 Newton 多边形计算（`verify_round3_physics.py`）确立了 $n = 3, \dots, 7$ **开链 $U_n^{\mathrm{chain}}$** 的完整算术谱系，精准呼应定理 2 在 $n = 3, 5, 6$ 的精确渐近斜率与 $n = 7$ 的天花板紧致性（见表 1）。此处 $M_{\mathrm{top}} := (\rho^{s_1} R_{U_n^{\mathrm{chain}}}) \bmod \rho$ 表示单步顶层布尔 PTM（区别于第 3.3 节的 $4 \times 4$ 空间转移矩阵 $M$）。定义 $\mathbb{F}_2$ 上的有限差分算子 $D_u g(x) := g(x + u) + g(x) \pmod 2$ 与单步三次相位 $g$ 的对称三线性极化 $B_a(u, v) := D_a D_u D_v g$，则 $h_a := \operatorname{rank}_{\mathbb{F}_2}(B_a)$ 为移位 $a \in \mathbb{F}_2^n$ 处的 Hessian 秩；对 $n = 7$，渐近斜率已严格证明等于 $4$，而有限时间公式 $s_T = 4T + 4$ 已在 $2 \le T \le 8$ 上精确核验：

**表 1：** 重叠相互作用 1D $3$-体踢动开链 $U_n^{\mathrm{chain}}$（$n = 3, \dots, 7$）的完整精确算术分类。

| 开链 $U_n^{\mathrm{chain}}$ | $\#\{a : h_a = \max_b h_b\}$ | $\operatorname{tr}_{\mathbb{F}_2} M_{\mathrm{top}}$ | 顶层 $\mathbb{F}_2$-秩（$M_{\mathrm{top}}^1, M_{\mathrm{top}}^2, \dots$） | 精确 $s_1, \dots, s_6$ | Newton $\beta$ | 精确斜率 | 定理 2 界 | 精确动力学行为 |
|---:|---:|---:|---|---|---:|---:|---:|---|
| **$n = 3$** | $7$ | $1$ | $14, 7, 1$（不动点） | $2, 4, 6, 8, 10, 12$ | $1$ | **$2$** | $= 2$（精确） | 全速 $s_T = 2T$；$T \ge 2$：$\mathcal{T}_{\mathrm{borrowed}}(((U_3^{\mathrm{chain}})^T)^{\otimes m}) \ge 2Tm + 2m + 1$ |
| **$n = 4$** | $14$ | $0$ | $56, 25, 2, 0$ | $2, 4, 6, 6, 6, 6$ | $2$ | **$0$** | $\le 2$ | 精确周期-$12$ 复苏（$(U_4^{\mathrm{chain}})^{12} = I$）；周期环在 $(U_4^{\mathrm{ring}})^6 = I$ 复苏 |
| **$n = 5$** | $16$ | $0$ | $32, 9, 0$（幂零！） | $4, 8, 10, 12, 14, 16$ | $2$ | **$2$** | $= 2$（精确） | **全时间模 $8$ 证书：** $s_1 = 4$，$s_T = 2T + 4$（$\forall T \ge 2$） |
| **$n = 6$** | $49$ | $1$ | **$196, 77, 21, 9, 1$**（不动点！） | $4, 8, 12, 16, 20, 24$ | $2$ | **$4$** | $= 4$（精确） | **4-块 CCZ 不动点（$T \ge 5$）：** $\mathcal{T}_{\mathrm{borrowed}}(((U_6^{\mathrm{chain}})^T)^{\otimes m}) \ge 4Tm + 4m + 1$（$T = 2, T \ge 5$） |
| **$n = 7$** | $32$ | $0$ | $64, 11, 0$（幂零！） | $6, 12, 16, 20, 24, 28$ | $5/2$ | **$4$** | $\le 4$（紧致！） | 精确渐近斜率 $4$（$s_T = 4T + 4$ 已核验 $2 \le T \le 8$） |

**核心有限宽机理：**
- **奇数宽度顶层塌缩与 $n = 5$ 全时间证明：** 对 $n = 5, 7$，极大秩移位集 $S$ 为维数 $\ge 3$ 的仿射子空间（$n = 5$ 为 $S = \{a_3 = 1\}$；$n = 7$ 为 $S = \{a_3 = a_5 = 1\}$），迫使 $M_{\mathrm{top}}^3 = 0$。但关键在于：**顶层幂零并不意味着动力学复苏**。对 $n = 5$，令 $Q_j := 4 \cdot 2^j R_{U_5^{\mathrm{chain}}}^j$ 与 $B_j := 4(A_5^{\mathrm{chain}} / 4)^j = 4 \cdot 2^{j/2} (U_5^{\mathrm{chain}})^j$，并定义展平自相关整数 Walsh 变换
  $$C_j(d, c) := \sum_{x \in \mathbb{F}_2^{10}} B_j[x]\, B_j[x \oplus d]\, (-1)^{x \cdot c} \qquad (d, c \in \mathbb{F}_2^{10}).$$
  记 $(d, c) = ((a', a), (b', b))$ 及 $y = (a', b')$、$x = (a, b)$（重排 $x_{\mathrm{flat}} = (x_{\mathrm{row}}, x_{\mathrm{col}}) \in \mathbb{F}_2^5 \times \mathbb{F}_2^5$），逐元素展开 $(R_{U^j})_{y, x} = 2^{-5} \operatorname{Tr}(H_y U^j H_x (U^j)^\dagger)$ 得精确等式
  $$C_j((a', a), (b', b)) = 128\, i^{w(y) - w(x)} (Q_j)_{y, x}.$$
  因 $U_5^{\mathrm{chain}}$ 为实正交矩阵，所有 $Y$-权重奇偶相反的矩阵元（$w(y) \not\equiv w(x) \pmod 2$）恒等于零，而在每个非零矩阵元上相位因子 $i^{w(y) - w(x)} \in \{\pm 1\}$（故处处有 $v_2(C_j((a', a), (b', b))) = 7 + v_2((Q_j)_{y, x})$）。精确整数计算（`verify_round3_physics.py`）核实了对全部 $2 \le j \le 12$ 均有 $Q_j \in \operatorname{Mat}(\mathbb{Z})$ 且至少含一个奇数元素（$j = 0, 1$ 时 $v_2(C_j) = 9, 8$，$2 \le j \le 12$ 时恒为 $7$），并认证 $C_{12} \equiv C_6 \pmod{1024}$，即 $Q_{12} - Q_6 \in 8\operatorname{Mat}(\mathbb{Z})$。于是对一切 $j \ge 6$，只要 $Q_{j-6} \in \operatorname{Mat}(\mathbb{Z})$，就有
  $$Q_{j+6} - Q_j = \frac{1}{4}(Q_{12} - Q_6)\, Q_{j-6} \in 2\operatorname{Mat}(\mathbb{Z}).$$
  从已验证的基区间 $0 \le j \le 12$ 出发施加强归纳，立得对一切 $j \ge 6$ 均有 $Q_j \in \operatorname{Mat}(\mathbb{Z})$ 且 $Q_{j+6} \equiv Q_j \not\equiv 0 \pmod 2$，严格证明 $s_1(U_5^{\mathrm{chain}}) = 4$ 且对**一切** $T \ge 2$ 精确有 $s_T(U_5^{\mathrm{chain}}) = 2T + 4$。
- **$n = 6$ 四块不动点（计算机辅助证明）：** 在非正交基变换 $Px = (x_1 + x_4, x_2, x_3, x_4, x_5, x_6 + x_3)$ 下（此特定两块解耦切变拟设因变量计数在 $n > 6$ 时失效，但不排除其他分解机制），单步相位解耦为两块 $\mathrm{CCZ}$，给出 $G(a, b) = F^{(3)}((Pa)_1, (P^{-\mathsf t} b)_1) F^{(3)}((Pa)_2, (P^{-\mathsf t} b)_2)$（$|S| = 49$）。在 $T = 2$ 时，$(M_{\mathrm{top}}^2)_{(a', b'), (a, b)} = G(b, a + a') G(a', b' + b)$ 经对称切变 $(a, b') \mapsto (a + a', b' + b)$ 辛等价于四个独立 $F^{(3)}$ 块之积，得 $\mathfrak{d}(f_{(U_6^{\mathrm{chain}})^2}^{\otimes m}) = 4m$。对全部 $4{,}096$ 列的穷举位集传播证实 $M_{\mathrm{top}}^6 = M_{\mathrm{top}}^5 = G(a', b') G(b, a)$，给出 $\mathfrak{d}(f_{(U_6^{\mathrm{chain}})^T}^{\otimes m}) = 4m$；由姊妹篇 II [CRG-II] 即得对 $T = 2$ 及一切 $T \ge 5$ 有 $\mathcal{T}_{\mathrm{borrowed}}(((U_6^{\mathrm{chain}})^T)^{\otimes m}) \ge 4Tm + 4m + 1$（因 $\det U_6^{\mathrm{chain}} = +1$，对所有 $m \ge 1$ 均无辅助可实现）。

---

## 5. 相互作用多体态的体积律近似稳定子秩

### 5.1 外部文献输入与分支级 Cauchy–Schwarz 约化引理

记魔态 $|T\rangle := T|+\rangle = \frac{1}{\sqrt{2}}(|0\rangle + e^{i\pi/4}|1\rangle)$ 与 $|\mathrm{CCZ}\rangle := \mathrm{CCZ}|+\rangle^{\otimes 3}$，并记 $c_T := 0.003403$ 与 $c_{\mathrm{CCZ}} := 0.013612$ 为 Labib 与 Russo（[LR26]，§1.1 与定理 1）所证的有限副本平面张量稳定性常数：对任意 $k \ge 1$ 及任意精确稳定子秩为 $\chi(\varphi)$ 的非零向量 $|\varphi\rangle$，
$$\frac{|\langle T^{\otimes k} | \varphi \rangle|^2}{\|\varphi\|_2^2} \le \chi(\varphi)\, 2^{-c_T k}, \qquad \frac{|\langle \mathrm{CCZ}^{\otimes k} | \varphi \rangle|^2}{\|\varphi\|_2^2} \le \chi(\varphi)\, 2^{-c_{\mathrm{CCZ}} k},$$
从而对任意 $0 \le \delta < 1$ 有 $\chi_\delta(|T\rangle^{\otimes k}) \ge (1 - \delta^2)\, 2^{c_T k}$ 与 $\chi_\delta(|\mathrm{CCZ}\rangle^{\otimes k}) \ge (1 - \delta^2)\, 2^{c_{\mathrm{CCZ}} k}$，其中 $\delta$-近似稳定子秩定义为
$$\chi_\delta(|\Psi\rangle) := \min\left\{\chi : \exists\,\text{稳定子态 } |s_i\rangle,\; \alpha_i \in \mathbb{C},\; \left\||\Psi\rangle - \sum_{i=1}^\chi \alpha_i |s_i\rangle\right\|_2 \le \delta\right\}.$$

以下引理将有限副本内积界从乘积态提升到在 Pauli-$Z$ 测量下具有**分支依赖**魔性数 $k(b)$ 与任意分支 Clifford $C_b$ 的真正纠缠多体波函数：

**引理 2（分支级 Cauchy–Schwarz 约化引理）。**  
设归一化 $N$-比特态 $|\Psi\rangle$ 在 $B \subset V$（记 $A = V \setminus B$，$p = 2^{-|B|}$）的 $Z$-基下分解为
$$|\Psi\rangle = \sum_{b \in \{0, 1\}^{|B|}} \sqrt{p}\, e^{i\theta_b} |b\rangle_B \otimes C_b \bigl(|\phi_0\rangle^{\otimes k(b)} \otimes |+\rangle^{\otimes (|A| - r_0 k(b))}\bigr),$$
其中 $e^{i\theta_b} \in U(1)$ 为任意单位模分支相位，$C_b$ 为作用在 $A$ 上的 Clifford 幺正算符（可任意依赖 $b$），$|\phi_0\rangle$ 为满足有限副本内积界 $|\langle \phi_0^{\otimes k} | \xi \rangle|^2 \le \chi(\xi)\, 2^{-c_0 k} \|\xi\|_2^2$（$\forall k \ge 1$ 及任意非零 $|\xi\rangle$）的 $r_0$-比特魔性态，且 $k(b) \in \mathbb{Z}_{\ge 0}$。则对**任意**精确稳定子秩为 $\chi(\varphi)$ 的非零向量 $|\varphi\rangle$（允许跨 $A \cup B$ 的任意全局纠缠），均有
$$\chi(\varphi) \ge \frac{|\langle \Psi | \varphi \rangle|^2}{\|\varphi\|_2^2 \, \mathbb{E}_{b \sim \mathrm{Unif}(\{0, 1\}^{|B|})}\!\left[2^{-c_0 k(b)}\right]}.$$
进而对任意 $0 \le \delta < 1$，
$$\chi_\delta(|\Psi\rangle) \ge \frac{1 - \delta^2}{\mathbb{E}_{b \sim \mathrm{Unif}(\{0, 1\}^{|B|})}\!\left[2^{-c_0 k(b)}\right]}.$$

*证明。* 写 $|\varphi\rangle = \sum_{b \in \{0, 1\}^{|B|}} |b\rangle_B \otimes |\varphi_b\rangle_A$，则 $\sum_b \|\varphi_b\|_2^2 = \|\varphi\|_2^2$。因 Pauli-$Z$ 投影作用于每个稳定子分量后要么为零、要么仍为未归一化稳定子态，故每个 $|\varphi_b\rangle$ 的稳定子秩 $\le \chi(\varphi)$。记 $|\psi_b\rangle := e^{i\theta_b} C_b(|\phi_0\rangle^{\otimes k(b)} \otimes |+\rangle^{\otimes (|A| - r_0 k(b))})$。对每个分支 $b$：
- 若 $k(b) = 0$，由通常 Cauchy–Schwarz 不等式有 $|\langle \psi_b | \varphi_b \rangle| \le \|\varphi_b\|_2 \le \sqrt{\chi(\varphi)\, 2^{-c_0 \cdot 0}}\,\|\varphi_b\|_2$（因 $\chi(\varphi) \ge 1$）；
- 若 $k(b) \ge 1$，令 $|\tilde{\varphi}_b\rangle := \langle +|^{\otimes (|A| - r_0 k(b))} C_b^\dagger |\varphi_b\rangle$，其稳定子秩仍 $\le \chi(\varphi)$，满足 $\|\tilde{\varphi}_b\|_2 \le \|\varphi_b\|_2$ 且 $|\langle \psi_b | \varphi_b \rangle| = |\langle \phi_0^{\otimes k(b)} | \tilde{\varphi}_b \rangle|$。若 $|\tilde{\varphi}_b\rangle = 0$ 或内积为零则不等式平凡成立；否则有限副本内积假设给出
  $$|\langle \psi_b | \varphi_b \rangle| = |\langle \phi_0^{\otimes k(b)} | \tilde{\varphi}_b \rangle| \le \sqrt{\chi(\varphi)\, 2^{-c_0 k(b)}}\,\|\tilde{\varphi}_b\|_2 \le \sqrt{\chi(\varphi)\, 2^{-c_0 k(b)}}\,\|\varphi_b\|_2.$$

按权重 $\sqrt{p}$ 对所有 $b$ 求和并应用 Cauchy–Schwarz 不等式得
$$|\langle \Psi | \varphi \rangle| \le \sum_b \sqrt{p}\,|\langle \psi_b | \varphi_b \rangle| \le \sqrt{\chi(\varphi)} \left(\sum_b p\, 2^{-c_0 k(b)}\right)^{1/2} \left(\sum_b \|\varphi_b\|_2^2\right)^{1/2} = \sqrt{\chi(\varphi)\, \mathbb{E}_b[2^{-c_0 k(b)}]}\,\|\varphi\|_2,$$
证毕第一式。对任意满足 $\||\Psi\rangle - |\varphi\rangle\|_2 \le \delta < 1$ 的 $|\varphi\rangle$，必有 $|\varphi\rangle \ne 0$ 且向 $\mathbb{C}|\varphi\rangle$ 的最优正交投影满足 $1 - |\langle \Psi | \varphi \rangle|^2 / \|\varphi\|_2^2 \le \||\Psi\rangle - |\varphi\rangle\|_2^2 \le \delta^2$，即 $|\langle \Psi | \varphi \rangle|^2 / \|\varphi\|_2^2 \ge 1 - \delta^2$。对全体 $\delta$-逼近态取下确界即得 $\chi_\delta$ 下界。$\square$

### 5.2 3-体 CCZ 超图态普适诱导匹配定理、最优 2D 堆积与升级 3D Freudenthal $1/8$ 构造

设 $H = (V, E_3)$ 为任意 $3$-一致超图（重边模 $2$ 约简），记 $n_v := |1\rangle\langle 1|_v$、$n_e := \prod_{v \in e} n_v$，考虑经 Clifford 修饰的不动点 $\mathrm{CCZ}$ 超图态
$$|\Psi_H\rangle = C \exp\!\left(-i\pi\sum_{e \in E_3} n_e - i\pi\sum_{(u, v) \in E_2} J_{uv} n_u n_v - i\frac{\pi}{2}\sum_{v \in V} s_v n_v\right) |+\rangle^{\otimes |V|}$$
其中 $J_{uv}, s_v \in \mathbb{Z}$ 为任意整数，$C$ 为任意全局 Clifford 算符。定义诱导匹配数 $\alpha_{\mathrm{ind}}(H)$ 为两两顶点不相交的超边 $e_1, \dots, e_k \in E_3$ 的最大数目，使得其顶点并集 $A = \bigsqcup_{i=1}^k e_i$ 上的导出子超图不含 $E_3$ 的其他任何超边。

**定理 4（相互作用 $3$-体超图态的近似稳定子秩）。**  
对任意 $0 \le \delta < 1$，
$$\chi_\delta(|\Psi_H\rangle) \ge (1 - \delta^2)\, 2^{c_{\mathrm{CCZ}}\,\alpha_{\mathrm{ind}}(H)} = (1 - \delta^2)\, 2^{0.013612\,\alpha_{\mathrm{ind}}(H)}.$$

*证明。* 利用 Clifford 不变性剥去 $C$ 并对 $B = V \setminus A$ 做 Pauli-$Z$ 测量。在每个测量分支 $b \in \{0, 1\}^{|B|}$ 上，所有跨边界超边 $e' \notin \{e_1, \dots, e_k\}$ 在 $A$ 上均降为次数 $\le 2$ 的 Clifford 相位（$CZ, Z, \pm 1$），故对 $|\phi_0\rangle = |\mathrm{CCZ}\rangle$ 确定性成立 $k(b) \equiv \alpha_{\mathrm{ind}}(H)$。取 $c_0 = c_{\mathrm{CCZ}}$ 套用引理 2 即完证。$\square$

利用所输入的精确有理 Labib–Russo 文献常数 $c_{\mathrm{CCZ}} = 0.013612$ 及其精确值或保守向下舍入商（$c_{\mathrm{CCZ}}/4 = 0.003403$ 精确，$c_{\mathrm{CCZ}}/5 = 0.0027224 > 0.002722$，$c_{\mathrm{CCZ}}/6 = 0.00226866\dots > 0.002268$，$c_{\mathrm{CCZ}}/8 = 0.00170150$ 精确），在典型多体晶格上获得如下堆积密度与指数下界（见表 2）：

**表 2：** 3-体 $\mathrm{CCZ}$ 不动点多体波函数的诱导匹配堆积密度与认证 $\chi_\delta$ 指数（均带前置因子 $(1 - \delta^2)$）。

| 量子多体模型（不动点 CCZ 波函数） | 渐近密度 $\alpha_{\mathrm{ind}}(H) / N$ | 最优性状态 | 符号与已认证 $\chi_\delta$ 指数 |
|---|---:|---|---|
| **1D 相互作用 $3$-体开链**（$N$ 自旋） | $\lfloor(N+1)/4\rfloor / N \to \mathbf{1/4}$ | 紧致（边界 $O(1)$） | $\frac{c_{\mathrm{CCZ}}}{4}N - O(1) = 0.003403\, N - O(1)$ |
| **2D 三角晶格 CCZ 态**（$3 \mid L_x, L_y$ 时为 $3$-可着色 $\mathbb{Z}_2^3$ SPT） | **$\mathbf{1/5}$** | **已证最优**（周期精确；非周期渐近最优） | $\frac{c_{\mathrm{CCZ}}}{5}N - O(\partial) \ge 0.002722\, N - O(\partial)$ |
| **2D Union-Jack 晶格 CCZ 态**（Miller–Miyake [MM16] MBQC 资源态） | **$\mathbf{1/6}$** | **已证最优**（周期精确；非周期渐近最优） | $\frac{c_{\mathrm{CCZ}}}{6}N - O(\partial) \ge 0.002268\, N - O(\partial)$ |
| **3D Freudenthal 四面体剖分**（唯一三角面集合） | $\ge \mathbf{1/8}$ | **构造性下界**（$8$-着色；最优性开放） | $\ge \frac{c_{\mathrm{CCZ}}}{8}N - O(\partial) = 0.00170150\, N - O(\partial)$ |
| **一般稀疏 $3$-一致自旋玻璃**（$e$ 条超边，最大顶点度 $D \ge 1$；$D = 0$ 时平凡为 $0$） | $\ge e / [3N(1 + 2D)D]$ | 贪心体积律界（$\alpha_{\mathrm{ind}} \ge \frac{e}{3(1 + 2D)D}$） | $\Omega(e / D^2)$ |

- **2D 三角晶格 $1/5$ 最优性证明：**
  - *下界（开矩形 $L_x \times L_y$ 上截断至完整 $2$-列与 $5$-行块得 $2\lfloor L_x/2\rfloor \lfloor L_y/5\rfloor$；在 $L_x \ge 4$ 为偶且 $5 \mid L_y$ 的非退化兼容环面上精确达 $N/5$）：* 周期重复 $5$-行、列周期 $2$ 的顶点占据模式 `11111111 / 10101010 / 01010101 / 11111111 / 00000000`（第 $0, 1$ 行在偶列构成上三角形，第 $2, 3$ 行构成下三角形，第 $4$ 行为空缓冲行）。已在 $12 \times 15$ 开边界与环面上核实零多余导出三角形（$36$ 个导出三角形 / 共 $308$ 或 $360$ 面）。注意周期 $3$-可着色 $\mathbb{Z}_2^3$ SPT 诠释需额外满足 $3 \mid L_x, L_y$（例如 $6 \mid L_x, 15 \mid L_y$ 同时兼容着色与堆积）。
  - *上界（任意 $L_x, L_y \ge 3$ 非退化环面上 $m \le N/5$；对任意非周期堆积渐近最优）：* $3m$ 个被占顶点各有 $6$ 个相异邻点：本三角形内占 $2$ 个，紧邻两翼必空（否则生成多余导出三角形），余下 $2$ 个相邻邻点至多占 $1$ 个，故导出边数 $E \le 9m/2$。记环面上含 $j$ 个被占顶点的三角面数为 $F_j$，则 $F_3 = m$、$F_2 = 2E - 3m$、$F_1 = 18m - 2F_2 - 3m$，从而 $0 \le F_0 = 2N - 19m + 2E \le 2N - 10m \implies m \le N/5$。对开矩形 $L_x \times L_y$（$L_x, L_y \ge 2$）上的任意非周期堆积，外补一空行一空列闭合为非退化环面而不引入任何多余三角形，得 $m \le (L_x + 1)(L_y + 1)/5$，证毕非周期渐近最优密度 $1/5$。

- **2D Union-Jack 晶格 $1/6$ 最优性证明（环面 $N = 2C$：$C$ 个方格角点 $+ C$ 个面心；开块 $N = 2C + O(L_x + L_y)$）：**
  - *下界（$L_x \times L_y$ 角点开块上 $2\lfloor L_x/2\rfloor \lfloor(L_y - 1)/3\rfloor$；$L_x \ge 4$ 为偶且 $3 \mid L_y$ 非退化兼容环面上精确达 $N/6$）：* 在开块上自一个空角点行起按共享边界空行的方式重复 `空、满、满、空`，将每个满角点行朝其相邻空行一侧与偶列水平边及面心配对（已在 $12 \times 15$ 环面上核实 $60/720$ 导出三角形）。
  - *上界（$L_x, L_y \ge 3$ 非退化环面上 $m \le N/6$；经空缓冲环面闭合得非周期渐近最优）：* 每个选中面心恰需 $2$ 个相邻被占角点与 $2$ 个空角点。任何空角点不能接触 $3$ 个选中面心（否则环绕该角点的连续三方格会迫使中间方格有 $3$ 个空角点）。对空角点–选中面心关联双计数得 $2m \le 2(C - 2m) \implies m \le C/3 = N/6$。

- **3D Freudenthal 剖分升级 $1/8$ 构造（$8$-着色证明——最优性开放）：**  
  将每个单位立方体（开盒要求 $L_x, L_y, L_z \ge 2$ 以保证真正三维立方体；兼容周期环面要求 $8 \mid L_x, 4 \mid L_y, 4 \mid L_z$）沿三个有向增量 $d_1 = -\mathbf{e}_x$、$d_2 = \mathbf{e}_y$、$d_3 = \mathbf{e}_z$（反射 $x$ 定向以在水平切片上与 2D 三角晶格一致）剖分为 $6$ 个 Kuhn 四面体，取唯一三角面集合。定义 $8$-着色
  $$c(x, y, z) := -x + 2y + 2z \pmod 8,$$
  精确占据颜色 $\{0, 1, 5\}$ 的全部顶点，取每个颜色-$0$ 顶点 $p$ 为中心并选定三元组
  $$e_p := \{p,\; p - \mathbf{e}_x,\; p - \mathbf{e}_x + \mathbf{e}_y + \mathbf{e}_z\}.$$
  *诱导匹配与强独立中心证明：* 三个增量 $(d_1, d_2, d_3)$ 对应色增量 $(1, 2, 2) \pmod 8$。Kuhn 剖分的每个三角面皆可写为链 $\{p', p' + u, p' + u + v\}$，其中 $u, v$ 为 $\{d_1, d_2, d_3\}$ 两个非空不相交子集之和，全部可能的有序色增量对恰有 $7$ 种：$\{(1,2), (1,4), (2,1), (2,2), (2,3), (3,2), (4,1)\}$。逐一检验模 $8$ 下全部 $3 \times 7$ 种组合可知，三顶点均落于 $\{0, 1, 5\}$ 的**唯一**三角面起色为 $0$ 且增量对为 $(1, 4)$，唯一锁定 $u = -\mathbf{e}_x$ 与 $v = \mathbf{e}_y + \mathbf{e}_z$，即 $e_p$。在无穷晶格及兼容周期环面（$8 \mid L_x, 4 \mid L_y, 4 \mid L_z$）上，平移映射 $p \mapsto p - \mathbf{e}_x$（色 $0 \to 1$）与 $p \mapsto p - \mathbf{e}_x + \mathbf{e}_y + \mathbf{e}_z$（色 $0 \to 5$）均构成到被占颜色的双射，故选中三角面两两不相交且构成精确诱导匹配。同时，剖分中每条有向边的色增量均属于 $\{1, 2, 3, 4, 5\} \pmod 8$（绝不为 $0 \pmod 8$），故无任何边或三角面连接两个颜色-$0$ 顶点：中心集构成**强独立集**。在兼容周期环面上此构造精确给出 $N/8$ 个三元组（已在 $8 \times 8 \times 4$ 核实 `32/3072`、在 $8 \times 20 \times 4$ 核实 `80/7680`）。在有限开盒（$L_x, L_y, L_z \ge 2$）上，将无穷匹配限制于完整落入盒内的三元组，得 $\alpha_{\mathrm{ind}}(H) \ge \alpha_{\mathrm{ind}}^{\mathrm{si}}(H) \ge N/8 - O(\partial)$（例如 $10 \times 6 \times 6$ 开盒含 `25` 个完整三元组），在**渐近密度**上严格超越较简单的隔偶层 $1/10$ 构造（`verify_round3_physics.py`；有限开盒具体计数取决于边界奇偶）。$1/8$ 是否最优仍为开放问题。

- **小型 2D 三角 SPT 贴片精确综合 $T$-门下界（引用姊妹篇 II [CRG-II]，定理 3；全部 $\det = +1$）：**  
  $2 \times 3$ 开块（$4$ 面）：$(s, \nu) = (4, 6) \implies \mathcal{T}_{\mathrm{borrowed}} \ge 9$；$3 \times 3$ 开块（$8$ 面）：$(8, 9) \implies \mathcal{T}_{\mathrm{borrowed}} \ge 12$；$3 \times 3$ 环面（$18$ 面）：$(4, 6) \implies \mathcal{T}_{\mathrm{borrowed}} \ge 9$；$3 \times 4$ 开块（$12$ 面）：$(10, 12) \implies \mathcal{T}_{\mathrm{borrowed}} \ge 15$。

**注记 2（物理严谨性说明）。** 定理 4 刻画精确不动点 $\mathrm{CCZ}$ 波函数（及其全局 Clifford 轨道），与 Ellison–Kato–Liu–Hsieh [EKLH21] 的对称性保护魔性框架互补，而不宣称在 SPT 相内对一般非 Clifford 微扰保持不变；同时我们明确区分 $3$-可着色 $\mathbb{Z}_2^3$ 三角模型与单 $\mathbb{Z}_2$ Levin–Gu 模型。

### 5.3 纯 2-体量子 Ising 淬火：顶点度奇偶二分律

一个极具物理根本性的问题是：证明指数级近似稳定子秩是否必须引入三体相互作用或纵向磁场，抑或**纯 $2$-体 Ising 动力学**本身即已足够？定理 5 证明，经典物理晶格上的纯 $2$-体量子 Ising 淬火已经呈现出精确的顶点度奇偶二分律与体积律指数近似稳定子秩。

**定理 5（纯 $2$-体量子 Ising 淬火的近似稳定子秩）。**  
设 $G = (V, E)$ 为任意有限简单图，$C$ 为任意全局 Clifford 幺正算符，定义作为**无量纲耦合角 $\theta := J\tau$** 之函数的纯 $2$-体 Ising 淬火态（允许附加任意对角 Clifford $CZ, S, Z$ 门修饰）：
$$|\Psi_G(\theta)\rangle := C \exp\!\left(-i \theta \sum_{(u, v) \in E} Z_u Z_v\right) |+\rangle^{\otimes |V|}.$$
定义精确符号常数（已在 `verify_thermodynamic_floquet.py` 中经纯 `Fraction` 外包有理区间认证）：
$$c_{\mathrm{even}} := -\log_2\!\left(\frac{1 + 2^{-c_T}}{2}\right) > 0.00170049 \qquad (\text{其中 } c_T/2 = 0.00170150,\; c_{\mathrm{even}}/2 > 0.00085024,\; c_{\mathrm{even}}/3 > 0.00056683).$$
则对任意整数 $q \in \mathbb{Z}$ 及任意 $0 \le \delta < 1$：
1. **（奇数度扇区，$\theta = \frac{(2q+1)\pi}{8}$——确定性 $|T\rangle$ 约化）：** 对任意所有顶点在 $G$ 中均具**奇数**度的独立集 $A_{\mathrm{odd}} \subseteq V$，
   $$\chi_\delta\!\left(|\Psi_G(\tfrac{(2q+1)\pi}{8})\rangle\right) \ge (1 - \delta^2)\, 2^{c_T\, |A_{\mathrm{odd}}|} = (1 - \delta^2)\, 2^{0.003403\, |A_{\mathrm{odd}}|}.$$
   特别地，在任意**周期 $3$-正则简单 2D 蜂窝晶格**（或周期 $3$-正则简单 3D 超蜂窝晶格，其中 $|A_{\mathrm{odd}}| = N/2$；排除存在重邻点的退化小商图，开边界贴片限制至内部度-$3$ 格点仅损 $O(\partial)$）上：
   $$\chi_\delta\!\left(|\Psi_{\mathrm{hc}}(\tfrac{(2q+1)\pi}{8})\rangle\right) \ge (1 - \delta^2)\, 2^{(c_T/2)\, N} = (1 - \delta^2)\, 2^{0.00170150\, N}.$$
2. **（偶数度扇区，$\theta = \frac{(2q+1)\pi}{16}$——精确 $\mathbb{F}_2$-秩约化）：** 对任意所有顶点在 $G$ 中均具**偶数**度的独立集 $A_{\mathrm{even}} \subseteq V$，记其到 $B = V \setminus A_{\mathrm{even}}$ 的双邻接矩阵为 $M_{A, B} \in \mathbb{F}_2^{|A_{\mathrm{even}}| \times |B|}$ 并设 $r := \operatorname{rank}_{\mathbb{F}_2}(M_{A, B})$，则
   $$\chi_\delta\!\left(|\Psi_G(\tfrac{(2q+1)\pi}{16})\rangle\right) \ge (1 - \delta^2)\, \left(\frac{2}{1 + 2^{-c_T}}\right)^r = (1 - \delta^2)\, 2^{c_{\mathrm{even}}\, r} \ge (1 - \delta^2)\, 2^{0.00170049\, r}.$$
   具体而言，由对 $M_{A, B}$ 的单位上三角消元：
   - **1D Ising 链/环：** 开链（$N \ge 3$，取交替内点）有 $r = \lfloor(N - 1)/2\rfloor$，简单偶环（$N \ge 4$ 偶数）有 $r = N/2 - 1$（精确环期望 $\bigl(\frac{1 + 2^{-c_T}}{2}\bigr)^{N/2} + \bigl(\frac{2^{-c_T} - 1}{2}\bigr)^{N/2}$），得 $\chi_\delta \ge (1 - \delta^2)\, 2^{0.00085024\, N - O(1)}$；
   - **$D$-维超立方晶格 $\mathbb{Z}^D$**（2D 方格、3D 立方及任意 $D \ge 1$）：在开盒 $\prod_{i=1}^D [0, L_i - 1]$（$L_i \ge 3$）上选取内部顶点的**较大奇偶类**，得 $r \ge \bigl\lceil\frac{1}{2}\prod_{i=1}^D(L_i - 2)\bigr\rceil = \frac{N}{2} - O\bigl(\sum_{i=1}^D \prod_{j \ne i} L_j\bigr)$；在**偶 $L \ge 4$** 环面 $\mathbb{Z}_L^D$ 上有 $r \ge \frac{L^D}{2} - L^{D-1}$（并在下文证明 $L \times L$ 2D 方格环面精确等式 $r = \frac{L^2}{2} - L$，而退化简单 $2 \times 2$ 环面的双邻接矩阵为 $\left(\begin{smallmatrix}1&1\\1&1\end{smallmatrix}\right)$、秩为 $1$）。故 $\chi_\delta \ge (1 - \delta^2)\, 2^{0.00085024\, N - O(\sum_i \prod_{j \ne i} L_j)}$；
   - **2D 三角晶格**（对角线为 $(i+1, j)\text{--}(i, j+1)$ 的剖分，取 $3$-着色独立集 $A = \{x - y \equiv 0 \pmod 3\}$）：在开盒（$L_x, L_y \ge 3$）上保留 $A$ 的内部顶点（$1 \le x \le L_x - 2, 1 \le y \le L_y - 2$，均具偶数度 $6$），或在 **$3 \mid L_x, L_y$** 兼容环面上保留完整色类 $A$（仅在构造下文单位上三角子式时删去两条边界行 $y \in \{0, L_y - 1\}$），均给出 $r \ge \frac{N}{3} - O(L_x + L_y)$（环面上经截行子式满足 $r \ge \frac{L_x(L_y - 2)}{3}$；另行在 $L = 3, 6, \dots, 30$ 的 $L \times L$ 环面上核实的精确秩 $r = L^2/3 - 2$ 对应未删行的**完整色类**双邻接矩阵 $M_{A, B}$），得 $\chi_\delta \ge (1 - \delta^2)\, 2^{0.00056683\, N - O(L_x + L_y)}$。

*证明。* 剥去 $C$ 并对 $B = V \setminus A$ 做 $Z$ 测量，记测量自旋 $s_u = (-1)^{b_u} = 1 - 2b_u \in \{\pm 1\}$。$B$ 内部边（及 $B$ 内附加 $CZ, S, Z$）仅贡献全局分支相位 $e^{i\theta_b}$；因 $A$ 为独立集，$A$ 内无 Ising $Z_v Z_{v'}$ 边，每个比特 $v \in A$ 独立受到单比特旋转
$$\exp(-i \theta M_v(b) Z_v)|+\rangle = \frac{e^{-i \theta M_v(b)}}{\sqrt{2}}\!\left(|0\rangle + e^{2i \theta M_v(b)}|1\rangle\right), \qquad M_v(b) := \sum_{u \in N(v)} s_u = d_v - 2\sum_{u \in N(v)} b_u.$$
任何可选的对角 Clifford 修饰（$A$ 内可纠缠的 $CZ$、跨 $A, B$ 作为条件 $Z$ 的 $CZ$ 及 $A$ 内局域 $S, Z$）均整体吸收进 $A$ 上的分支 Clifford $C_b$，故每个分支均 **Clifford 等价于上述乘积态**。

- **（1）** 当 $\theta = \frac{(2q+1)\pi}{8}$ 且 $d_v$ 为奇数时，$2q + 1$ 与 $M_v(b)$ 对所有 $b$ 均为奇数，故 $2\theta M_v(b) = \frac{\pi}{4}(\text{奇数})$，每个 $v \in A_{\mathrm{odd}}$ 确定性 Clifford 等价于 $|T\rangle$（$k(b) \equiv |A_{\mathrm{odd}}|$）。取 $c_0 = c_T$ 套用引理 2 即毕。
- **（2）** 当 $\theta = \frac{(2q+1)\pi}{16}$ 且 $d_v$ 为偶数时，$2\theta M_v(b) = \frac{\pi}{4}(2q + 1)\bigl(\frac{d_v}{2} - \sum_{u \in N(v)} b_u\bigr)$，故比特 $v \in A_{\mathrm{even}}$ Clifford 等价于 $|T\rangle$ 当且仅当 $X_v(b) := \frac{d_v}{2} + (M_{A, B} b)_v \equiv 1 \pmod 2$，否则等价于 $|+\rangle$。选出 $r = \operatorname{rank}_{\mathbb{F}_2}(M_{A, B})$ 个线性无关行 $A' \subseteq A_{\mathrm{even}}$，则 $k(b) \ge \sum_{v \in A'} X_v(b) =: k'(b)$，且仿射映射 $b \mapsto (X_v(b))_{v \in A'}$ 满射到 $\mathbb{F}_2^r$（纤维大小恒为 $2^{|B| - r}$）。因此 $(X_v(b))_{v \in A'}$ 为精确独立同分布 $\mathrm{Bernoulli}(1/2)$ 随机变量，给出 $\mathbb{E}_b[2^{-c_T k(b)}] \le \mathbb{E}_b[2^{-c_T k'(b)}] = \bigl(\frac{1 + 2^{-c_T}}{2}\bigr)^r$，套用引理 2 完证。
- *（单位上三角 $\mathbb{F}_2$-秩证明与 2D 方格环面精确核）：* 在开超立方盒 $\prod_{i=1}^D [0, L_i - 1]$（$L_i \ge 3$）中，令 $A_{\mathrm{int}}$ 为内部顶点 $\prod_{i=1}^D [1, L_i - 2]$ 中的**较大奇偶类**（$\sum x_i \equiv 0$ 或 $1 \pmod 2$），则 $|A_{\mathrm{int}}| = \lceil\frac{1}{2}\prod_{i=1}^D (L_i - 2)\rceil$。按 $(x_D, \dots, x_1)$ 字典升序排列 $A_{\mathrm{int}}$，并将每行 $\mathbf{x} \in A_{\mathrm{int}}$ 对应到列 $\mathbf{x} - \mathbf{e}_D \in B$。$\mathbf{x} - \mathbf{e}_D$ 在 $A_{\mathrm{int}}$ 中的所有邻点 $\mathbf{x}'$ 均满足 $x'_D \le x_D$，且仅当 $\mathbf{x}' = \mathbf{x}$ 时取等号。由此得到的 $|A_{\mathrm{int}}| \times |A_{\mathrm{int}}|$ 子矩阵为**单位上三角矩阵**（主对角线全 $1$，对角线下方全 $0$），在 $\mathbb{F}_2$ 上满秩可逆。在偶-$L$ 环面 $\mathbb{Z}_L^D$（$L \ge 4$ 偶数）上，删去两层边界切片 $x_D \in \{0, L - 1\}$ 共移除 $L^{D-1}$ 个 $A$ 顶点，在余下 $L^D/2 - L^{D-1}$ 个顶点上构成同样的单位上三角子矩阵。完全相同的映射 $(x, y) \mapsto (x, y - 1)$ 原样适用于 2D 三角晶格 $3$-着色 $A = \{x - y \equiv 0 \pmod 3\}$（开盒保留内点 $1 \le x \le L_x - 2, 1 \le y \le L_y - 2$；$3 \mid L_x, L_y$ 环面删去两边界行 $y \in \{0, L_y - 1\}$，以防 $y = 1$ 对应列 $(x, 0)$ 周期回卷至 $y' = L_y - 1$）：$(x, y - 1)$ 在 $A_{\mathrm{keep}}$ 中的所有邻点均满足 $y' \le y$，且 $y' = y$ 处唯一邻点为 $(x, y)$（因 $(x - 1, y)$ 满足 $(x - 1) - y \equiv 2 \pmod 3$，故 $\notin A$）。

  最后，为在每个偶 $L \ge 4$ 的 $L \times L$ 2D 方格环面上证明**精确等式** $r = L^2/2 - L$，我们显式构造 $L$ 个线性无关的核函数 $f \in \ker(M_{A, B}^{\mathsf t}) \subset \mathbb{F}_2^A$（即在每个奇格点 $(u, v) \in B$ 处满足 $f(u+1, v) + f(u-1, v) + f(u, v+1) + f(u, v-1) = 0 \pmod 2$）：
  - 首先，对模 $L$ 的 $L/2$ 个偶剩余类上的任意函数 $g, h : 2\mathbb{Z}_L \to \mathbb{F}_2$，$f(x, y) := g(x + y) + h(x - y)$ 在每个奇点 $(u, v)$ 恒满足离散 $\mathbb{F}_2$-Laplace 方程（因 $u + v \pm 1$ 与 $u - v \pm 1$ 各出现两次）；模去常数平移 $(g, h) \mapsto (g + 1, h + 1)$ 后张成 $\ker(M_{A, B}^{\mathsf t})$ 的 $(L/2 + L/2 - 1) = (L - 1)$ 维子空间。
  - 其次，提升到 $\mathbb{Z}^2$ 中 $x + y$ 为偶的格点，定义扭转波 $\tilde{f}(x, y) := \lfloor(x + y)/L\rfloor + \lfloor(x - y)/L\rfloor \pmod 2$。在 $(x, y) \mapsto (x + L, y)$ 或 $(x, y + L)$ 下两取整项均各变 $\pm 1$，故 $\tilde{f}$ 在两个坐标方向上均为 $L$-周期并在 $\mathbb{Z}_L^2$ 上良定义，且仍恒满足同一离散 $\mathbb{F}_2$-Laplace 方程。进而，平移算子 $\Delta(f)(x, y) := f(x + L/2, y + L/2) + f(x, y) \pmod 2$ 在所有周期波 $g(x + y) + h(x - y)$ 上恒为零（因 $(x + L/2) + (y + L/2) = x + y + L$ 且 $(x + L/2) - (y + L/2) = x - y$），而在 $\tilde{f}$ 上恒有 $\Delta(\tilde{f})(x, y) \equiv 1$。因此 $\tilde{f}$ 与上述 $(L - 1)$ 维周期波族线性无关，证毕 $\dim\ker(M_{A, B}^{\mathsf t}) \ge L$，从而精确有 $r = L^2/2 - L$。$\square$

### 5.4 第 5 层级（$\mathrm{CC}T$）二次 Fourier 偏置定理与一般第 $(r+2)$ 层级星孤立定理

考虑由 Clifford 层级**第 $(r+2)$ 阶**对角门 $C^{r-1}T$ 生成的奇数 $\pi/4$ $r$-一致超图态（$r \ge 2, q \in \mathbb{Z}$；Cui–Gottesman–Krishna [CGK17]，特别地 $T$ 为第 $3$ 阶、$\mathrm{C}T$ 为第 $4$ 阶、$3$-体 $\mathrm{CC}T$ 为**第 $5$ 阶**）。记 $n_v := |1\rangle\langle 1|_v$、$n_e := \prod_{v \in e} n_v$，整数边重数 $m_e \in \mathbb{Z}$（简单超图即对每条边有 $m_e = 1$），设 $C$ 为任意全局 Clifford 幺正算符，$E_{\mathrm{dress}}$ 为 $V$ 上独立指定的任意无向点对集（当 $r = 2$ 时允许与 $E_r$ 重叠），$J_{uv}, s_v \in \mathbb{Z}$ 为任意定义对角 Clifford 修饰的整数：
$$|\Psi_H^{(r)}(\tfrac{(2q+1)\pi}{4})\rangle = C \exp\!\left(-i \frac{(2q+1)\pi}{4}\sum_{e \in E_r} m_e n_e - i\pi\sum_{(u, v) \in E_{\mathrm{dress}}} J_{uv} n_u n_v - i\frac{\pi}{2}\sum_{v \in V} s_v n_v\right) |+\rangle^{\otimes |V|}.$$
因所有满足 $m_e \equiv 0 \pmod 8$ 的超边均作用为恒等算符 $\exp(-i\frac{(2q+1)\pi}{4} m_e n_e) = I$，定义**相位支承**与**奇重数支承**
$$E_{\mathrm{phase}} := \{e \in E_r : m_e \not\equiv 0 \pmod 8\}, \qquad E_{\mathrm{odd}} := \{e \in E_r : m_e \equiv 1 \pmod 2\}$$
（简单超图情形 $E_{\mathrm{phase}} = E_{\mathrm{odd}} = E_r$）。对任意在 $E_{\mathrm{phase}}$ 中构成**强独立集**的子集 $A \subseteq V$（即 $E_{\mathrm{phase}}$ 中无任何超边同时包含 $A$ 的两个顶点）及 $B := V \setminus A$ 上任意计算基赋值 $b \in \{0, 1\}^{|B|}$，每个包含 $v \in A$ 的超边 $e \in E_{\mathrm{phase}}$ 均满足 $e \setminus \{v\} \subseteq B$，故分支相位指数
$$N_v(b) := \sum_{\substack{e \in E_{\mathrm{phase}} \\ v \in e}} m_e \prod_{u \in e \setminus \{v\}} b_u \qquad (v \in A)$$
作为纯粹依赖 $b$ 的函数严格良定义。

**注记 3（星孤立不能控制诱导匹配——显式 $7$-顶点反例）。**  
定义*星孤立超边数* $\alpha_{\mathrm{star}}(H)$ 为两两顶点不相交的超边 $e_i = \{v_i\} \cup U_i \in E_{\mathrm{odd}}$（$|U_i| = r - 1$）的最大数目 $m$，要求 $A = \{v_1, \dots, v_m\}$ 在 $E_{\mathrm{phase}}$ 中强独立，且对任意 $i \ne j$ 无任何 $e \in E_{\mathrm{odd}}$ 同时命中 $v_j$ 与 $U_i$ 中任一顶点。与朴素直觉相反，即使对简单 $3$-一致超图，不等式 $\alpha_{\mathrm{star}}(H) \ge \alpha_{\mathrm{ind}}(H)$ 亦**不成立**：在 $7$-顶点 $11$-边超图 $V = \{a, b, c, d, e, f, z\}$、$E = \{\{a, b, c\}, \{d, e, f\}\} \cup \{\{i, j, z\} : i \in \{a, b, c\},\, j \in \{d, e, f\}\}$ 上，$\{a, b, c\}$ 与 $\{d, e, f\}$ 构成诱导匹配（$\alpha_{\mathrm{ind}} = 2$），但任意两相异顶点均共处于某条超边中（$2$-截面为 $K_7$），迫使 $\alpha_{\mathrm{star}} = 1 < 2 = \alpha_{\mathrm{ind}}$（`verify_thermodynamic_floquet.py`）。即便在第 5.2 节的 2D 三角环面（$12 \times 15$）最优堆积中，所选 $36$ 个三角形也因相邻三角形的顶点共享晶格边而无法构成星孤立族。

令人惊叹的是，对 $r = 3$（$\mathrm{CC}T$），**条件独立性完全不必要**：二次 Walsh–Fourier 偏置界在任意跨块线性耦合下依然稳健成立，全面恢复四大经典晶格上的体积律下界！

**定理 6（3-体第 5 层级 $\mathrm{CC}T$ 超图态的二次 Fourier 偏置定理）。**  
设 $H = (V, E_3)$ 为带整数边重数 $m_e$ 的 $3$-一致超图（简单情形对每条边有 $m_e = 1$）。定义 $\alpha_{\mathrm{ind}}^{\mathrm{si}}(H)$ 为两两顶点不相交超边 $e_i = \{v_i, x_i, y_i\} \in E_{\mathrm{odd}}$ 的最大数目 $m$，要求它们在 $\bigsqcup_{i=1}^m e_i$ 上构成 **$E_{\mathrm{odd}}$ 中的诱导匹配**，且所选中心集 $A = \{v_1, \dots, v_m\}$ 构成 **$E_{\mathrm{phase}}$ 中的强独立集**（$E_{\mathrm{phase}}$ 中无超边含 $A$ 的两个顶点）。令
$$c_{\pi/4} := -\log_2\!\left(\frac{3 + 2^{-c_T}}{4}\right) > 0.00084999 \qquad (\text{且 } c_{\pi/4}/8 > 0.00010624).$$
则对任意整数 $q \in \mathbb{Z}$ 及任意 $0 \le \delta < 1$：
$$\chi_\delta\!\left(|\Psi_H^{(3)}(\tfrac{(2q+1)\pi}{4})\rangle\right) \ge (1 - \delta^2)\,\left(\frac{4}{3 + 2^{-c_T}}\right)^{\alpha_{\mathrm{ind}}^{\mathrm{si}}(H)} = (1 - \delta^2)\, 2^{c_{\pi/4}\,\alpha_{\mathrm{ind}}^{\mathrm{si}}(H)} \ge (1 - \delta^2)\, 2^{0.00084999\,\alpha_{\mathrm{ind}}^{\mathrm{si}}(H)}.$$
特别地，在第 5.2 节的堆积上选取强独立中心，在全部四大经典晶格上立得体积律指数下界：
- **1D 开链（$N$ 自旋）：** 取每个选中三元组最左顶点 $\implies \alpha_{\mathrm{ind}}^{\mathrm{si}} = \lfloor(N + 1)/4\rfloor = N/4 + O(1)$（密度 $\to 1/4$）；
- **2D 三角晶格：** 取满占行 $0, 3 \bmod 5$ 中的偶列顶点 $\implies \alpha_{\mathrm{ind}}^{\mathrm{si}} \ge 2\lfloor L_x/2\rfloor \lfloor L_y/5\rfloor$（在 $L_x \ge 4$ 偶、$5 \mid L_y$ 非退化兼容环面上精确达 $N/5$）；
- **2D Union-Jack 晶格：** 取选中面心 $\implies \alpha_{\mathrm{ind}}^{\mathrm{si}} \ge 2\lfloor L_x/2\rfloor \lfloor(L_y - 1)/3\rfloor$（在 $L_x \ge 4$ 偶、$3 \mid L_y$ 非退化兼容环面上精确达 $N/6$）；
- **3D Freudenthal 剖分（第 5.2 节 $8$-着色）：** 取颜色-$0$ 中心 $c(x, y, z) = -x + 2y + 2z \equiv 0 \pmod 8$ $\implies \alpha_{\mathrm{ind}}^{\mathrm{si}} \ge N/8 - O(\partial)$（在 $8 \mid L_x, 4 \mid L_y, 4 \mid L_z$ 兼容环面上精确达 $N/8$；开盒要求 $L_x, L_y, L_z \ge 2$），得 $\chi_\delta \ge (1 - \delta^2)\, 2^{0.00010624\, N - O(\partial)}$。

*证明。* 剥去 $C$ 并对 $B = V \setminus A$ 做 $Z$ 测量。因 $A$ 在 $E_{\mathrm{phase}}$ 中强独立，无任何非 Clifford 超边同时触及 $A$ 的两个顶点，故在分支 $b \in \{0, 1\}^{|B|}$ 上每个 $v_i \in A$ 分别获得相位 $\exp\bigl(-i\frac{(2q+1)\pi}{4} N_{v_i}(b)\, n_{v_i}\bigr)$（其余 Clifford $CZ, S, Z$ 吸收进 $C_b$，全局分支相位为 $e^{i\theta_b}$），其 Clifford 等价于 $|T\rangle$ 当且仅当 $X_i(b) := N_{v_i}(b) \bmod 2 = 1$，否则等价于 $|+\rangle$。

固定 $U := \bigsqcup_{i=1}^m \{x_i, y_i\}$ 之外的所有测量结果 $b_{\mathrm{rest}}$，余下 $2m$ 个独立均匀随机位 $(x, y) = (x_1, y_1, \dots, x_m, y_m) \in \mathbb{F}_2^{2m}$。因 $e_1, \dots, e_m$ 在 $A \cup U$ 上构成 **$E_{\mathrm{odd}}$ 中的诱导匹配**，$e_i = \{v_i, x_i, y_i\}$ 是包含 $v_i$ 且命中 $U$ 中两顶点的**唯一奇重数超边**（任何触及 $v_i$ 的偶重数边 $e \in E_{\mathrm{phase}} \setminus E_{\mathrm{odd}}$ 对 $N_{v_i}(b)$ 仅贡献偶数，在模 $2$ 下消失）。其余每条包含 $v_i$ 的奇重数超边要么全落于 $U$ 外（贡献常数入 $c_i$），要么命中 $B \setminus U$ 中一顶点及 $U$ 中至多一顶点（贡献关于 $(x, y)$ 的线性项）。因此，在给定 $b_{\mathrm{rest}}$ 条件下，
$$X_i(x, y) = x_i y_i + \ell_i(x_1, y_1, \dots, x_m, y_m) + c_i \pmod 2,$$
其中 $\ell_i$ 为任意 $\mathbb{F}_2$-线性型（允许任意跨块线性耦合，故 $X_1, \dots, X_m$ 无需独立），$c_i \in \mathbb{F}_2$。

对任意子集 $S \subseteq [m]$，和式 $\sum_{i \in S} X_i(x, y) = \sum_{i \in S} x_i y_i + L_S(x, y) + c_S$ 在 $\mathbb{F}_2^{2m}$ 上的交错双线性型恰由 $S$ 上 $|S|$ 个不相交双曲块 $\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$ 与 $S^c$ 上的零块构成（精确秩 $2|S|$）。对 $S$ 之外的 $2m - 2|S|$ 个坐标求和：若 $S$ 外存在任意非零线性系数则和为零；否则分解为 $|S|$ 个独立的二元二次和 $\frac{1}{4}\sum_{x_i, y_i \in \mathbb{F}_2} (-1)^{x_i y_i + \alpha_i x_i + \beta_i y_i} = \frac{1}{2}(-1)^{\alpha_i \beta_i}$。因此对**一切** $S \subseteq [m]$ 均有 $\bigl|\mathbb{E}_{x, y}[(-1)^{\sum_{i \in S} X_i}]\bigr| \in \{0, 2^{-|S|}\}$，尤其有
$$\left|\mathbb{E}_{x, y}\!\left[(-1)^{\sum_{i \in S} X_i}\right]\right| \le 2^{-|S|}.$$
令 $a := 2^{-c_T} \in (0, 1)$，利用系数均非负的精确展开 $a^{X_i} = \frac{1+a}{2} + \frac{1-a}{2}(-1)^{X_i}$ 得
$$\mathbb{E}_{x, y}\!\left[a^{\sum_{i=1}^m X_i}\right] = \sum_{S \subseteq [m]} \left(\frac{1+a}{2}\right)^{m - |S|}\left(\frac{1-a}{2}\right)^{|S|}\mathbb{E}_{x, y}\!\left[(-1)^{\sum_{i \in S} X_i}\right] \le \sum_{S \subseteq [m]} \left(\frac{1+a}{2}\right)^{m - |S|}\left(\frac{1-a}{2}\right)^{|S|} 2^{-|S|} = \left(\frac{3 + a}{4}\right)^m.$$
再对 $b_{\mathrm{rest}}$ 取平均并套用引理 2 即得证。四大晶格中心集的强独立性已由第 5.2 节确立（`verify_thermodynamic_floquet.py`）。$\square$

**定理 7（一般 $r$ 星孤立超边定理、第 $(r+2)$ 层级 $C^{r-1}T$ 与 $r = 2$ 数算符相互作用淬火）。**  
设 $H = (V, E_r)$ 为带整数边重数 $m_e$ 的 $r$-一致超图（$r \ge 2$；简单情形对每条边有 $m_e = 1$）。则对任意 $q \in \mathbb{Z}$ 与 $0 \le \delta < 1$：
1. *（任意 $r \ge 2$）* 使用上文定义的星孤立超边数 $\alpha_{\mathrm{star}}(H)$，
   $$\chi_\delta\!\left(|\Psi_H^{(r)}(\tfrac{(2q+1)\pi}{4})\rangle\right) \ge (1 - \delta^2)\,\left(\frac{2^{r-1}}{2^{r-1} - 1 + 2^{-c_T}}\right)^{\alpha_{\mathrm{star}}(H)}.$$
2. *（纯 $2$-体数算符相互作用淬火，$r = 2$）* 对任意简单图 $G = (V, E)$ 上的态 $|\Psi_G^{(2)}(\frac{(2q+1)\pi}{4})\rangle = C e^{-i\frac{(2q+1)\pi}{4}\sum_{(u, v) \in E} n_u n_v}|+\rangle^{\otimes N}$（允许任意全局与对角 Clifford 修饰）以及**任意**独立集 $A \subseteq V$（完全不限顶点度奇偶），记 $k_{\mathrm{rk}} := \operatorname{rank}_{\mathbb{F}_2}(M_{A, B})$，则
   $$\chi_\delta\!\left(|\Psi_G^{(2)}(\tfrac{(2q+1)\pi}{4})\rangle\right) \ge (1 - \delta^2)\,\left(\frac{2}{1 + 2^{-c_T}}\right)^{k_{\mathrm{rk}}} \ge (1 - \delta^2)\, 2^{0.00170049\, k_{\mathrm{rk}}}.$$

*证明。* （1）剥去 $C$ 并对 $B = V \setminus A$ 做 $Z$ 测量。因中心集 $A = \{v_1, \dots, v_m\}$ 在 $E_{\mathrm{phase}}$ 中强独立，无任何非 Clifford 超边同时触及 $A$ 中两顶点，故在分支 $b \in \{0, 1\}^{|B|}$ 上每个 $v_i \in A$ 分别获得相位 $\exp\bigl(-i\frac{(2q+1)\pi}{4} N_{v_i}(b)\, n_{v_i}\bigr)$（其余 Clifford $CZ, S, Z$ 吸收进 $C_b$，全局分支相位为 $e^{i\theta_b}$），其 Clifford 等价于 $|T\rangle$ 当且仅当分支魔性指示位 $X_i(b) := N_{v_i}(b) \bmod 2 = 1$，否则等价于 $|+\rangle$。固定 $\bigsqcup_{i=1}^m U_i$ 之外的 $b_{\mathrm{rest}}$ 后，星孤立性保证 $X_1, \dots, X_m$ 分别依赖互不相交的位块 $x^{(i)} \in \mathbb{F}_2^{r-1}$ 从而相互独立。因 $e_i \in E_{\mathrm{odd}}$，每个 $X_i(x^{(i)})$ 含唯一最高次单项式 $\prod_{u \in U_i} x_u$（奇系数），在 $\mathbb{F}_2$ 上次数精确为 $r - 1$。由 Möbius 反演其真值表 Hamming 重量必为奇数（$\ge 1$），故 $\Pr[X_i = 1 \mid b_{\mathrm{rest}}] \ge 2^{-(r-1)}$ 且 $\mathbb{E}[2^{-c_T \sum X_i} \mid b_{\mathrm{rest}}] \le (1 - 2^{-(r-1)}(1 - 2^{-c_T}))^m$；对 $b_{\mathrm{rest}}$ 取平均并套用引理 2 即毕。（2）测量 $B = V \setminus A$ 对每个 $v \in A$ 施加 $\exp(-i\frac{(2q+1)\pi}{4}(\sum_{u \in N(v)} b_u) n_v)$，给出相对相位指数 $-(2q + 1)(M_{A, B} b)_v \pmod 2$，无任何度数奇偶约束；原样套用定理 5（2）的线性秩论证即毕。$\square$

---

## 6. 资源模型区分与诚实适用边界

**表 3：** 资源模型分离与严格适用边界。

| 成果族 | 计费资源与允许操作 | 已证下界 | 严格边界与非宣称范围 |
|---|---|---|---|
| **1. 精确热力学极限与有限宽 Floquet（第 3–4 节）** | 离散步数 $T$ 下的无辅助（$\mathcal{T}$）与借用辅助（$\mathcal{T}_{\mathrm{borrowed}}$）无测量 Clifford+$T$（允许任意重编译；所有 $n \ge 3$ 的 1D 链 $U_n^{\mathrm{chain}}, U_n^{\mathrm{ring}}$ 均可无辅助实现） | **重叠 1D 链/环：** 联合与双累次极限 $\lim s_T/(nT) = 2/3$（$n = 3k$ 开链/环、$n \equiv 5 \bmod 6$ 开链），具零 $O(1)$ 下界、一致余项 $\le 4n$（归一化 $\le 4/T$）与 Fekete 空间极限；$U_5^{\mathrm{chain}}$：$s_T = 2T + 4$（$T \ge 2$）；$\mathcal{T}_{\mathrm{borrowed}}(((U_6^{\mathrm{chain}})^T)^{\otimes m}) \ge 4Tm + 4m + 1$（$T = 2$ 或 $T \ge 5$，$m \ge 1$）。**单块 $V_r^{\mathrm{block}}$（$r \ge 3$）：** $\mathcal{T}_{\mathrm{borrowed}}(((V_r^{\mathrm{block}})^T)^{\otimes m}) \ge 2(r - 2)Tm + 2m + 1$（$T \ge 2$，$m \ge 1$；仅 $r \ge 4, T$ 奇、$m = 1$ 需 $1$ 根借用辅助） | 适用于 $J\tau/\hbar = \pi$ 处的精确/借用辅助综合（关于 $\theta$ 不连续）；门密度 $\liminf/\limsup$ 落于 $[2/3, 7]$；$U_7^{\mathrm{chain}}$ 渐近斜率已证为 $4$ 且已核验 $s_T = 4T + 4$（$2 \le T \le 8$）；$n \equiv 1 \pmod 3$（$n \ge 7$）与 $n \equiv 2 \pmod 6$ 的匹配斜率下界仍开放；不涵盖清洁辅助综合 $V\lvert\psi, 0\rangle = U\lvert\psi\rangle\lvert 0\rangle$ 或自适应测量 |
| **2. 近似稳定子秩（第 5 节）** | 纯态；任意全局稳定子线性组合（$\chi$ 项，欧氏误差 $\delta < 1$） | 全部带前置因子 $(1 - \delta^2)$：**CCZ（$\alpha_{\mathrm{ind}}$）：** $2^{c_{\mathrm{CCZ}}\,\alpha_{\mathrm{ind}}}$（$c_{\mathrm{CCZ}} = 0.013612$；三角 $c_{\mathrm{CCZ}}N/5 \ge 0.002722\,N$ [兼容环面 $L_x \ge 4$ 偶、$5 \mid L_y$；开边界贴片具 $O(\partial)$ 损失]，Union-Jack $c_{\mathrm{CCZ}}N/6 \ge 0.002268\,N$ [兼容环面 $L_x \ge 4$ 偶、$3 \mid L_y$；开边界贴片具 $O(\partial)$ 损失]，Freudenthal $c_{\mathrm{CCZ}}N/8 = 0.00170150\,N$ [兼容环面 $8 \mid L_x, 4 \mid L_y, 4 \mid L_z$；$L_i \ge 2$ 开盒具 $O(\partial)$ 损失]）；**2-体 Ising（$\theta = J\tau$）：** 周期 $3$-正则简单蜂窝 $\theta = \frac{(2q+1)\pi}{8} \to 2^{0.00170150\,N}$（开块损 $O(\partial)$），$\mathbb{Z}^D$（$L_i \ge 3$ 开盒/偶 $L \ge 4$ 环面）$\theta = \frac{(2q+1)\pi}{16} \to 2^{0.00085024\,N - O(\sum_i \prod_{j \ne i} L_j)}$，2D 三角 $\theta = \frac{(2q+1)\pi}{16}$（$L_x, L_y \ge 3$ 开块内点/$3 \mid L_x, L_y$ 环面）$\to 2^{0.00056683\,N - O(L_x + L_y)}$；**第 5 层级 $\mathrm{CC}T$（$\alpha_{\mathrm{ind}}^{\mathrm{si}}$，经 $E_{\mathrm{phase}}/E_{\mathrm{odd}}$）：** $2^{0.00084999\,\alpha_{\mathrm{ind}}^{\mathrm{si}}}$（1D/三角/UJ，3D Freudenthal $\ge 0.00010624\,N - O(\partial)$）；**一般第 $(r+2)$ 层级（$\alpha_{\mathrm{star}}$，经 $E_{\mathrm{phase}}/E_{\mathrm{odd}}$）：** $\bigl(\frac{2^{r-1}}{2^{r-1} - 1 + 2^{-c_T}}\bigr)^{\alpha_{\mathrm{star}}}$ | 约束近似稳定子秩 $\chi_\delta$（以 Labib–Russo [LR26] 定理 1 为文献输入），并不直接等同于电路门数、深度或魔态蒸馏开销；适用于所指明的精确无量纲角度及其全局 Clifford 轨道，而非一般连续角度或 SPT 相内任意非 Clifford 微扰 |

**未来开放问题：**
1. *1D 踢动 $3$-体 Floquet 链的剩余剩余类：* 判定所有不复苏宽度 $n \equiv 1 \pmod 3$（$n \ge 7$）与 $n \equiv 2 \pmod 6$（$n \ge 8$）的 $\lim_{T \to \infty} s_T(U_n^{\mathrm{chain}})/T$ 是否均紧致饱和引理 1 的斜率天花板，并将空间转移矩阵方法推广至 2D 踢动 $3$-体模型。
2. *近似稳定子秩的连续角度稳定性：* 探究在离散淬火角 $\theta = \frac{(2q+1)\pi}{8}$ 或 $\frac{(2q+1)\pi}{16}$ 附近施加微小连续微扰后，体积律 $\chi_\delta$ 标度是否依然保持，且不要求各分支具有精确的 $|T\rangle$ 相位。
3. *3D Freudenthal 最优诱导匹配密度：* 缩小本文构造性 $1/8$ $8$-着色下界与 3D Freudenthal 四面体剖分 $\alpha_{\mathrm{ind}}(H)/N$ 未知上界之间的间隙。

---

## 7. 可复现精确机器核验账本

本篇对应的三套核验程序位于 `../code/`，全部强制执行 `if not __debug__: raise RuntimeError("run without -O")`，在 `python3 -B -W error` 下均以退出码 `0` 零警告通过，在 `python3 -B -W error -O` 下均以 `RuntimeError: run without -O` 中止（见表 4）。尤其地，`verify_thermodynamic_floquet.py` **完全使用精确 Python 任意精度整数、纯 `Fraction` 外包有理区间、带前置整数溢出守护的有界 NumPy `int64` Walsh 变换与 SymPy 精确多项式算术**（经 AST 核实：零浮点字面量、零 `Decimal`、零数值容差、零 `math.inf`），并配独立物理符号锚点，击杀全部已测淬火角、Clifford 修饰、结构、直方图、堆积与算术符号突变。

**表 4：** 冻结精确验证脚本与 SHA-256 摘要（物理多体篇）。

| 脚本 | 耗时 | 精确核验范围 | SHA-256 |
|---|---:|---|---|
| [`../code/verify_floquet_fixed_point.py`](../code/verify_floquet_fixed_point.py) | ~1 s | $(V_3^{\mathrm{block}})^T$（$T = 1..6$）与 $(V_4^{\mathrm{block}})^T$（$T = 1..5$）精确整数 PTM 弹道 `sde` 与 $T \ge 3$ 秩-$1$ 不动点；对称环耦合 $m = 2, 3, 4$ 环交换压力测试（从 `jiuling_audit_xingche_thm.py` 相对导入 GF(2) 工具） | `f66d45dcd7ce811340aa92137a6d4bf8d86477277120ffad29a9fac948d2d2da` |
| [`../code/verify_round3_physics.py`](../code/verify_round3_physics.py) | ~60 s | $n = 3..7$ 1D 开链精确 Newton 斜率、$n = 4$ 周期-$12$ / 环周期-$6$ 复苏、$n = 5$ 模 $8$ 周期 $6$ 全时间证书、$n = 6$ 4,096 列穷举秩-$1$ 不动点、$n = 7$ 精确 $T = 1..8$；2D 三角（$36/360$）、Union-Jack（$60/720$）与旧版 3D Freudenthal（$12/1440$）堆积证人；2D SPT 贴片显式断言 `sde`、$\nu$ 与 $\det = +1$ | `24322401d082e3ed19125cb87ee826e5fad2b9be08eec9678a585b4d5f06efdc` |
| [`../code/verify_thermodynamic_floquet.py`](../code/verify_thermodynamic_floquet.py) | ~8 s | $M^3 = 2N$、三次 $2$-Eisenstein 与 Tribonacci 特征多项式、$n = 3..12$ 开链/环暴力 $\operatorname{Tr}(A_n)$、模 $8$ 周期 $8$ 轨道、稠密幂迹与多时间转移矩阵迹对比（开链 $n = 3..8, T = 1..4$）、逐元素赋值 $\min v_2((A^T)_{xy}) \ge \lceil(T - 1)W\rceil$（开链 $n = 3..8$ 与环 $n = 3, 6$，$T = 1..5$）、精确 PTM 一致余项（开链 $n = 3, 5$ 与环 $n = 3$，$T = 1..5$；开链/环 $n = 6$，$T = 1, 2$）、$s_1(n)$（$n = 3..12$）；在所输入 Labib–Russo 常数条件下对全部展示导出向下舍入指数常数的纯 `Fraction` 外包有理区间认证；带物理符号锚点的独立模 $32$ 核验与精确分支直方图（蜂窝、Petersen+$CZ$/$S^{-p}$/$Z$、1D 环、2D 方格 $3 \times 4$、混合 $r = 2$ 淬火、耦合 $3$-体 $\mathrm{CC}T$，及 $4$-体星孤立 $C^3T$ 显式结构断言、精确 $2 \times 2$ 条件联合矩阵 $H_{b_8 b_9}$ 与精确直方图 `{0:156,1:72,2:28}`）；$L = 2$ 简单环面（`rk=1`）、偶方格环面核（$L = 4, 6, \dots, 12$）、三组奇数开盒 `(5,), (5,5), (3,5,5)`、3D 立方环面（$L = 4, 6$）与 2D 三角环面（$L = 3, 6, \dots, 30$）；$7$-顶点反例；全部 $1{,}024$ 组 $2$-块 Fourier 偏置精确多项式；全部 $4$ 大晶格强独立中心含升级 3D Freudenthal $1/8$ 着色（`32/3072`、`80/7680` 含 `union(*sel)==occ`、开盒 `25`）；穷举奇重校验（$r = 2, 3, 4$） | `17c4c34619e392f923f951081287a64a6d22f1dd3b2c074ed902fd0f6fa60b18` |

---

## 参考文献

- **[ATG26]** OpenAI, *Arithmetic tensor geometry*，OpenAI Math Release 预印本 `OAI:Arithmetic-tensor-geometry-December-11-2026`（2026 年 12 月 11 日）。
- **[CGK17]** S. X. Cui, D. Gottesman, and A. Krishna, *Diagonal gates in the Clifford hierarchy*, Phys. Rev. A **95**, 012329 (2017), `arXiv:1608.06596`.
- **[CRG-II]** Coglib 课题组，《辛拉格朗日次数、余各向同性约化、通用 $3$ 阶短词排除与 Clifford+$T$ 电路综合的双嵌入子式下界》，姊妹篇 II，2026。
- **[EKLH21]** T. D. Ellison, K. Kato, Z.-W. Liu, and T. H. Hsieh, *Symmetry-protected sign problem and magic in quantum phases of matter*, Quantum **5**, 612 (2021), `arXiv:2010.13803`.
- **[GKMR14]** D. Gosset, V. Kliuchnikov, M. Mosca, and V. Russo, *An algorithm for the $T$-count*, Quantum Inf. Comput. **14**, 1261–1276 (2014), `arXiv:1308.4134`.
- **[GS13]** B. Giles and P. Selinger, *Exact synthesis of multiqubit Clifford+$T$ circuits*, Phys. Rev. A **87**, 032332 (2013), `arXiv:1212.0506`.
- **[JW23]** J. Jiang and X. Wang, *Lower bound for the $T$ count via unitary stabilizer nullity*, Phys. Rev. Applied **19**, 034052 (2023), `arXiv:2103.09999`.
- **[LR26]** F. Labib and V. Russo, *Exponential lower bounds on approximate stabilizer rank from planar tensor stability*, `arXiv:2612.22763` (2026).
- **[MM16]** J. Miller and A. Miyake, *Hierarchy of universal entanglement in 2D measurement-based quantum computation*, npj Quantum Inf. **2**, 16036 (2016), `arXiv:1508.02695`.
