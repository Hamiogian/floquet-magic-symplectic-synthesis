# 辛拉格朗日次数、余各向同性约化、通用 $3$ 阶短词排除与 Clifford+$T$ 电路综合的双嵌入子式下界

**作者：** Coglib 课题组  
**日期：** 2026 年 12 月 17 日（姊妹篇之二）  
**验证代码库：** `../code/`（`verify_lagrangian_degree.py`、`jiuling_audit_xingche_thm.py`、`verify_floquet_fixed_point.py`、`verify_round3_physics.py`、`verify_thermodynamic_floquet.py`；均在 `python3 -B -W error` 下零告警通过、拒绝 `-O` 参数，SHA-256 摘要见第 8 节）

> **署名诚实性、范围与文献依赖声明：** 本文所有定理、证明与机器精确验证证书均由三家 AI 模型（Gemini 4 Neon、GPT-6.3 Astra 与 Claude Opus 5.5）以 Coglib 课题组形式协作推导并经独立对抗审校完成（不主张任何人类个人作者署名权）。本文仅作为开放的非同行评议技术记录发布，不主张对正式同行评议期刊发表定位的占用，亦不对同期相关文献作概括性的优先权主张；我们诚挚欢迎人类研究者在独立核验、重构、拓展或整合这些结果后，依据期刊的署名与披露规范，以自身学术责任将其带入正式同行评议文献（并按学术惯例透明注明本记录出处）。本文是姊妹篇一（《相互作用自旋系统的精确热力学极限 2-进 Floquet 复杂度与体积律近似稳定子秩》[CRG-I]）的**电路综合与辛几何篇**。本文核心电路综合定理与证明（第 3–6 节）不依赖姊妹篇一或 Labib–Russo；附录 A.1 显式引用算术张量几何 [ATG26] 的阿贝尔码高斯割公式作为文献输入，第 8 节记录的是有限精确计算核验与证书，而非对每一项解析证明的形式化机器验证。全文严格区分无辅助精确综合、借用辅助精确综合、连续保真度门近似以及双嵌入与单嵌入子式下界（详见第 7 节）。

---

## 摘要

本文建立了一套融合 $\mathbb{F}_2$ 上 Pauli 路径辛拉格朗日几何、精确余各向同性辛约化、模 $8$ 相位多项式刚性与伽罗瓦双嵌入行列式不等式的理论工具箱，用于刻画多量子比特幺正算子的精确与近似 Clifford+$T$ 门复杂度下界：

1. **Pauli 路径辛拉格朗日布尔次数界（第 3 节）：** 将所有 Clifford 门拉至输入侧后，任意含 $t$ 个 $T$/$T^\dagger$ 门的 Clifford+$T$ 电路 $U = e^{i\phi} W C_{\mathrm{in}}$ 都会诱导出一个 $2n$ 维拉格朗日子空间 $\mathscr{L}_U = (S_{\mathrm{in}}^{-1} \oplus I_{2n})\mathscr{L}_W \subset \mathbb{F}_2^{4n}$ 以及内部路径干涉自由度 $k = \dim(\ker P \cap \ker L)$，满足 $t = s(U) \iff k = 0$（其中 $s(U) := \operatorname{sde}_{\sqrt{2}}(R_U)$ 为 Pauli 转移矩阵 PTM 的最小 $\sqrt{2}$ 分母指数）。在**无相位 Weyl 基** $W_x = X^a Z^b$ 中——其未约化仿射平面和满足精确高斯赋值界 $v_{\sqrt{2}}(S) \ge h$，而在厄米 Pauli 基中该未约化估计失效（以显式 $2$ 比特反例 $6$ 对比 $4 - 4i$ 证伪）——结合理想收缩 $(\sqrt{2})\mathbb{Z}[\zeta_8] \cap \mathbb{Z}[\sqrt{2}] = \sqrt{2}\mathbb{Z}[\sqrt{2}]$，我们证明顶层布尔 PTM $f_U := (\sqrt{2}^{s(U)} R_U) \bmod \sqrt{2}$ 满足
   $$\max_{z \in \mathbb{F}_2^{4n}} \deg_{\mathbb{F}_2}\!\left(f_U|_{z + \mathscr{L}_U}\right) \le (t - s(U)) - k.$$
   由此定义辛拉格朗日次数 $\mathfrak{d}(f_U) := \min_{\mathscr{L}\text{ 拉格朗日}} \max_z \deg_{\mathbb{F}_2}(f_U|_{z + \mathscr{L}})$，凡满足 $\mathfrak{d}(f_U) > 0$ 的幺正算子必有 $\mathcal{T}(U) \ge s(U) + \mathfrak{d}(f_U) + 1$。

2. **精确余各向同性约化、借用辅助不变性与对四个指定标准基线的线性超越（第 4 节）：** 证明分母可加性 $s(U \otimes V) = s(U) + s(V)$ 以及精确余各向同性余维数-次数恒等式 $\deg(f_U|_{z + \mathscr{L}}) = \operatorname{codim}_{\mathscr{L}}(\mathscr{L} \cap \widetilde{C}) + \deg(F|_{\pi(c) + K})$（对一切与 $z_0 + \widetilde{C}$ 相交的陪集成立，不相交陪集恒为零且次数为 $-\infty$），从而证出 $s$ 与 $\mathfrak{d}$ 在任意有限个数**借用辅助比特** $U \otimes I_{2^a}$ 下均保持不变，而张量乘以 $(HT)^h$ 使 $s$ 平移 $+h$ 且不改变 $\mathfrak{d}$。通过独立横断子归纳、对偶辛 $2$-环配对与显式外移位展开，严证对任意多体块 $r_1, \dots, r_m \ge 3$ 均有 $\mathfrak{d}(\prod_{i=1}^m F^{(r_i)}) = m$。由此获得：
   $$\mathcal{T}_{\mathrm{borrowed}}\!\left(\mathrm{CCZ}^{\otimes m} \otimes (HT)^{2m}\right) \ge 5m + 1 \qquad (m \ge 1,\;\text{无辅助可实现}),$$
   随 $m$ 线性同时超越 `sde`（$4m$）、幺正稳定子零度（$3m + 2$；Jiang–Wang [JW23]）、$T$-归一化 Choi 二进单调量（$4m$；Beverland 等 [BCG+20]）以及归一化通道鲁棒性 / 魔性容量基线（$\le 4m + O(1)$；Jones [Jon13] + Seddon–Campbell [SC19]）；并对纯 $r$-体块（$r \ge 4$）无需附加 $(HT)^h$ 即得
   $$\mathcal{T}_{\mathrm{borrowed}}\!\left((C^{r-1}Z)^{\otimes m}\right) \ge (2r - 3)m + 1 \qquad (\text{对一切 } m \ge 2 \text{ 无辅助可实现}),$$
   同样以 $\Omega(m)$ 线性超越 `sde`（$(2r - 4)m$）、`nullity`（$rm$）与 $T$-归一化 Choi 二进单调量。

3. **$3$ 比特 CCZ 刚性与通用精确 $3$ 阶布尔相位短词排除（第 5 节）：** 严证 $3$ 比特 $\mathrm{CCZ}$ 在右乘 Clifford 意义下被 $(s = 2, f_U = f_{\mathrm{CCZ}})$ 唯一确定（即必落入左陪集 $\mathrm{CCZ}\cdot\mathcal{C}_3$），并穷举分类全部 $5{,}040$ 个最短（$7$ 门）正规形无符号 Pauli 轴词（$30$ 条轨道，全部两两对易且满足 $(t, k, \operatorname{rank} P) = (7, 4, 3)$）。对**任意**代数正规形（ANF）具**精确次数 $\deg_{\mathbb{F}_2}(g) = 3$** 的对角布尔相位幺正算子 $U = \operatorname{diag}((-1)^{g(x)})$（任意比特数、允许任意借用辅助），结合两阶段根基剥离、模 $8$ 自正交性与列平坦性，证明
   $$\mathcal{T}_{\mathrm{borrowed}}(U) \ge \nu_{\mathrm{stab}}(U) + 3,$$
   立即给出所有 1D 相互作用三体开链（$n \ge 5$）的精确综合下界 $\mathcal{T}_{\mathrm{borrowed}} \ge n + 3$ 及若干 2D 三角 SPT 贴片的精确综合 $T$-计数下界（$9, 12, 9, 15$）。

4. **连续保真度覆盖数、$2^m \times 2^m$ 双嵌入张量子式分离与单嵌入弱 SWAP 下界（第 6 节）：** 建立纠缠保真度覆盖下界 $t \ge \lceil\log_2 K_U(1 - \eta^2)\rceil$（在满足命题 3 所列条件的平坦列情形及连续角 $3$-体 Ising 梯子上精确求出覆盖数 $K_U(1 - \eta^2)$，而不主张所得 $T$-门数下界普遍紧致）；构造显式 $2$ 比特 $8$-$T$ 证人，其展平后的 $2^m \times 2^m$ 张量幂子式证出 $t \ge 8m$——线性超越最强标量 PTM 单元素乘积范数界（$6m$）乃至仅使用绝对乘积范数不等式时穷举双副本 $2 \times 2$ 子式所能给出的最强门数下界（$15$ 对比 $16$；而命题 4(1) 相应的 $2$-进赋值下界则已可达到 $16$）——并满足双嵌入微扰稳定性 $t(V) \ge 8m - 2\log_2(1 + \alpha)$（$0 \le \alpha < 1$）；同时证明集体弱交换 $e^{-i\theta\,\mathrm{SWAP}_{A,B}}$ 的完整单嵌入物理误差下界 $t \ge \log_2 r + \log_2\frac{1}{\Delta + \eta}$，并坦诚揭示其与一阶元素计数的等价性。附录 A 收录两项独立的连续态纠缠展望结果：经 $3$ 副本图态基变换完成的算术张量几何稳定子 Crofton 恒等式证明，以及全割等秩多方态的初等强逆 SLOCC 保真度界。

---

## 1. 引言与既有基线对比

确定精确或近似综合目标多比特幺正算子 $U$ 所需的最小非 Clifford 门（$T$ 或 $T^\dagger$ 门）数量，是容错量子计算的核心难题。虽然显式电路构造可以给出上界，但在允许任意交错 Clifford 门（包括任意内部 Hadamard 门）与借用辅助比特的通用模型下，非平凡**下界**工具极为稀缺：

1. **最小分母指数（`sde`）** [GKMR14]：每个 $T$ 门最多向 Pauli 转移矩阵 $R_U$ 引入一个 $1/\sqrt{2}$ 因子，故 $\mathcal{T}_{\mathrm{borrowed}}(U) \ge s(U) := \operatorname{sde}_{\sqrt{2}}(R_U)$。但 `sde` 只看最大分母阶数，完全忽略了顶层分母的代数与几何结构。
2. **幺正稳定子零度（$\nu_{\mathrm{stab}}$）** [JW23]：用 $2n$ 减去被映射为带符号 Pauli 算子的输入标签子空间的维数可得 $\mathcal{T}_{\mathrm{borrowed}}(U) \ge \nu_{\mathrm{stab}}(U)$，但它在 $n$ 比特上恒受限于 $2n$，且对任意单比特门 $(HT)^h$ 永不超过 $2$。
3. **Choi 二进单调量与通道鲁棒性 / 魔性容量** [BCG+20, SC19]：在精确 Clifford+$T$ 幺正算子上，$T$-归一化 Choi 二进单调量恰好等于 $s(U)$；而具张量次可乘性的通道鲁棒性 / 魔性容量 $\log_2 \mathcal{R}_*(U) / \log_2 \sqrt{2}$ 受限于允许自适应测量的魔态注入小工具（例如 Jones 的 $4$-$T$ $\mathrm{CCZ}$ 小工具 [Jon13]），因此在 $\mathrm{CCZ}^{\otimes m} \otimes (HT)^{2m}$ 上永不超过 $4m + O(1)$。
4. **专用于无 Hadamard / 清洁辅助受限模型的下界**（如 Mazumder [Maz26] 在无 Hadamard 清洁辅助电路中证明的 $6m + 1$ 各向同性下界）：这类方法高度依赖电路内部不含 Hadamard 门，不适用于允许任意交错 Clifford 门的通用综合模型。

本文引入了一项源自 Pauli 路径相空间几何的新障碍——顶层布尔 PTM $f_U = (\sqrt{2}^{s(U)} R_U) \bmod \sqrt{2}$ 的**辛拉格朗日布尔次数 $\mathfrak{d}(f_U)$**。对任意借用辅助扩张 $\widetilde{U} := U \otimes I_{2^a}$（$a \ge 0$），任何含 $t$ 个 $T$ 门的分解都会在 $4(n+a)$ 维端点辛空间中刻出一个 $2(n+a)$ 维拉格朗日子空间 $\mathscr{L}_{\widetilde{U}} \subset \mathbb{F}_2^{4(n+a)}$，使 $f_{\widetilde{U}}$ 在其每个仿射陪集上的限制布尔代数正规形（ANF）次数均不超过 $(t - s(\widetilde{U})) - k$，再经余各向同性约化回到 $f_U$（命题 1）。一旦 $\mathfrak{d}(f_U) > 0$，电路内部必然发生路径干涉（$k \ge 1$），从而直接在 `sde` 之上叠加强化的加性增益 $\mathcal{T}_{\mathrm{borrowed}}(U) \ge s(U) + \mathfrak{d}(f_U) + 1$（定理 1–2、命题 1）。作为互补，对任意精确 $3$ 阶布尔相位幺正算子 $U = \operatorname{diag}((-1)^{g(x)})$，两阶段根基对齐结合模 $8$ 自正交性与列平坦性彻底排除了所有长度 $\le \nu_{\mathrm{stab}}(U) + 2$ 的借用辅助分解（定理 3）。最后，面向连续角度目标与高阶张量结构，本文建立了 Pauli 列覆盖保真度界（命题 3）、线性超越全部标量单元素乘积范数界的 $2^m \times 2^m$ 双嵌入张量子式界（命题 4）以及集体弱交换的单嵌入物理误差界（命题 5）。

在姊妹篇一 [CRG-I] 中，本文定理 1–2 与命题 1 仅用于强化有限宽踢动 Floquet 不动点的多副本下界（第 4 节），定理 3 仅用于小型 2D 三角 SPT 贴片的精确综合 $T$-计数下界（第 5.2 节）；姊妹篇一的热力学极限 Floquet 斜率定理本身不依赖本文。本文第 3–6 节的核心电路综合论证不依赖姊妹篇一或 Labib–Russo；行列式可实现性判据与既有资源单调量的比较采用文中明确引用的文献结果（附录 A.1 引用 [ATG26]），第 8 节记录五套精确 Python 脚本所提供的有限计算核验与证书。

---

## 2. 预备知识、Pauli 基与精确综合约定

令 $V = \mathbb{F}_2^{2n}$ 配备标准辛形式 $[x, x'] = a \cdot b' + b \cdot a' \pmod 2$，其中 $x = (a, b), x' = (a', b') \in \mathbb{F}_2^n \times \mathbb{F}_2^n$，矩阵表示为 $J = \left(\begin{smallmatrix} 0 & I_n \\ I_n & 0 \end{smallmatrix}\right)$。定义 $Y$-权重 $w(x) := |a \wedge b| = \sum_{q=1}^n a_q b_q \in \mathbb{Z}_{\ge 0}$、**无相位 Weyl 基** $W_x := X^a Z^b$ 以及**厄米 Pauli 基** $H_x := i^{w(x)} W_x$（故 $W_x = i^{-w(x)} H_x$ 且 $W_y^\dagger = i^{w(y)} H_y$）。对 $n$ 比特幺正算子 $U$，其 Pauli 转移矩阵（PTM，亦称通道表示 [GKMR14]）定义为
$$R_{y, x} := 2^{-n} \operatorname{Tr}(H_y U H_x U^\dagger) \qquad (\text{行 } y = \text{输出},\; \text{列 } x = \text{输入}),$$
而 Weyl 基 PTM $R^W_{y, x} := 2^{-n} \operatorname{Tr}(W_y^\dagger U W_x U^\dagger)$（满足 $U W_x U^\dagger = \sum_y R^W_{y, x} W_y$）与 $R$ 满足
$$R^W_{y, x} = i^{w(y) - w(x)} R_{y, x}.$$

记 $\rho := \sqrt{2}$，其赋值满足 $v_\rho(\rho) = 1$、$v_\rho(2) = 2$、$v_\rho(0) = \infty$（故 $v_2 = \frac{1}{2}v_\rho$）。每个精确 Clifford+$T$ 幺正算子 $U$ 在相差全局相位 $e^{i\phi}$ 的意义下存在 $\mathbb{Z}[\zeta_8, 1/\sqrt{2}]^{2^n \times 2^n}$ 中的精确矩阵代表元（而任意全局相位代表元 $e^{i\phi} U$ 不必落在该环中），且其全局相位不变的 PTM $R_U$ 恒落在 $\mathbb{Z}[1/\sqrt{2}]^{4^n \times 4^n}$ 内。定义：
- $\mathcal{T}(U)$：在所有无辅助比特、无测量的 Clifford+$T$ 电路中，精确实现某个 $e^{i\phi} U$（$\phi \in \mathbb{R}$）所需的最小 $T$ 或 $T^\dagger$ 门个数（若不存在则记为 $\infty$）；
- $\mathcal{T}_{\mathrm{borrowed}}(U) := \inf_{a \in \mathbb{Z}_{\ge 0}} \mathcal{T}(U \otimes I_{2^a})$：允许任意有限个 $a$ 借用辅助比特（严格实现全局算子 $e^{i\phi} U \otimes I_{2^a}$）的最小 $T$ 门个数；
- $s = s(U) := \operatorname{sde}_\rho(R_U) := \min\{m \in \mathbb{Z}_{\ge 0} : \rho^m R_U \in \mathbb{Z}[\rho]^{4^n \times 4^n}\}$；
- 顶层布尔矩阵 $M_U := (\rho^s R_U) \bmod \rho \in \mathbb{F}_2^{4^n \times 4^n}$ 及其布尔函数 $f_U(x, y) := (M_U)_{y, x}$，定义在配备端点辛形式 $\Omega((x, y), (x', y')) := [x, x'] + [y, y']$ 的 $V \oplus V$ 上；
- **辛拉格朗日次数** $\mathfrak{d}(f_U) := \min_{\mathscr{L}\text{ 拉格朗日}} \max_{z \in V \oplus V} \deg_{\mathbb{F}_2}(f_U|_{z + \mathscr{L}})$，约定 $\deg_{\mathbb{F}_2}(0) := -\infty$；
- 幺正稳定子零度 $\nu_{\mathrm{stab}}(U) := 2n - \log_2 \#\{x \in V : U H_x U^\dagger \in \{\pm H_y\}\}$ [JW23]。

**符号与精确综合行列式约定。** 全文中 $t$ 表示 $T$ 或 $T^\dagger$ 门数量，$A^{\mathsf t}$ 表示矩阵转置，除附录 A.2 显式指明的自然对数导数 $f'(1)/f(1)$ 外所有对数均以 $2$ 为底。全部基于 PTM 的下界仅依赖通道 $U(\cdot)U^\dagger$，对全局相位不敏感。当断言某幺正算子存在无辅助精确 Clifford+$T$ 实现时，我们对 $\mathbb{Z}[\zeta_8, 1/\sqrt{2}]^{2^n \times 2^n}$ 中的精确环代表元（而非任意全局相位倍数）应用 Giles–Selinger 行列式判据 [GS13, 推论 2]：允许的行列式取值为 $n = 1$ 时 $8$ 次单位根（$\zeta_8^k$），$n = 2$ 时 $4$ 次单位根（$i^k$），$n = 3$ 时 $\pm 1$，以及所有 $n \ge 4$ 时恒为 $+1$。

---

## 3. Pauli 路径辛几何与拉格朗日布尔次数界

### 3.1 Pauli 路径线性模型与拉格朗日结构

将所有 Clifford 门移至输入侧，任意含 $t$ 个 $T$ 门的 Clifford+$T$ 幺正算子**在相差全局相位 $e^{i\phi}$ 意义下**均可写为 $U = e^{i\phi} W C_{\mathrm{in}}$（例如 $T = e^{i\pi/8} e^{-i\frac{\pi}{8} Z}$，全局相位在 $R_U$ 中恒消去），其中 $C_{\mathrm{in}}$ 是 $n$ 比特 Clifford 算子，其辛作用为 $C_{\mathrm{in}} H_x C_{\mathrm{in}}^\dagger = \sigma_{\mathrm{in}}(x) H_{S_{\mathrm{in}} x}$（$S_{\mathrm{in}} \in \operatorname{Sp}(2n, \mathbb{F}_2)$，$\sigma_{\mathrm{in}}(x) \in \{\pm 1\}$），而
$$W = \prod_{j=t}^{1} e^{-i \epsilon_j \frac{\pi}{8} H_{p_j}}$$
是由轴矩阵 $P = (p_1, \dots, p_t) \in \mathbb{F}_2^{2n \times t}$ 与符号 $\epsilon_j \in \{\pm 1\}$ 决定的 Pauli $T$-旋转词。由 $R_U = R_W R_{C_{\mathrm{in}}}$，立刻有 $s(U) = s(W)$ 与 $f_U(x, y) = f_W(S_{\mathrm{in}} x, y)$。

定义严格下三角对易矩阵 $L \in \mathbb{F}_2^{t \times t}$ 为 $L_{ji} := [p_i, p_j]\mathbf{1}_{i < j}$，满足 $L + L^{\mathsf t} = P^{\mathsf t} J P$。一条输入为 $x \in V$、分支翻转向量为 $b \in \mathbb{F}_2^t$ 的 Pauli 路径依次经过中间标签 $x_j = x + \sum_{i \le j} b_i p_i$，其反对易指示映射为 $D(x, b) := P^{\mathsf t} J x + L b \in \mathbb{F}_2^t$，端点映射为 $E(x, b) := (x, x + P b) \in V \oplus V$。记内部路径自由度子空间为 $K_0 := \ker P \cap \ker L$，$k := \dim K_0$。

**引理 1（拉格朗日结构与 $t = s \iff k = 0$）。**  
对 $U = e^{i\phi} W C_{\mathrm{in}}$ 的旋转词 $W$：
1. $\dim \operatorname{coker} D = k$，$\mathscr{L}_W := E(\ker D) \subset V \oplus V$ 是 $2n$ 维拉格朗日子空间，且变换后的 $\mathscr{L}_U := (S_{\mathrm{in}}^{-1} \oplus I_{2n})\mathscr{L}_W$ 也是 $V \oplus V$ 中的 $2n$ 维拉格朗日子空间。
2. 对该分解，$t = s(U) \iff k = 0$。

*证明。* 向量 $u \in \mathbb{F}_2^t$ 属于 $\ker D^{\mathsf t}$ 当且仅当 $P u = 0$ 且 $L^{\mathsf t} u = 0$；而在 $\ker P$ 上有 $L^{\mathsf t} u = (L + P^{\mathsf t} J P)u = L u$，故 $\ker D^{\mathsf t} = K_0$，$\dim\operatorname{coker} D = k$，$\dim\ker D = 2n + k$。又 $\ker(E|_{\ker D}) = \{0\} \times K_0$，故 $\dim\mathscr{L}_W = 2n$。对任意 $(x, b), (x', b') \in \ker D$，利用 $[x, p_j] = (Lb)_j$ 与 $[x', p_i] = (Lb')_i$ 可得
$$\Omega(E(x, b), E(x', b')) = [x, x'] + [x + Pb, x' + Pb'] = [x, Pb'] + [Pb, x'] + [Pb, Pb'] = b^{\mathsf t}(L^{\mathsf t} + L + P^{\mathsf t} J P)b' = 0.$$
因此 $\mathscr{L}_W$ 为拉格朗日子空间，又因 $S_{\mathrm{in}}^{-1} \oplus I_{2n}$ 保辛形式 $\Omega$，故 $\mathscr{L}_U$ 亦为拉格朗日子空间。若 $k = 0$，则 $D$ 满射，从而 $D(x, b) = \mathbf{1}$ 有解且每个端点唯一决定路径（$b$ 由 $(x, x + Pb)$ 唯一确定），使 $\rho^t R_W$ 至少存在一个赋值为 $0$ 的元素，故 $s(U) = s(W) = t$。反之，若 $k > 0$，下文定理 1（取 $q = 0$）立刻推出 $t - s(U) \ge k \ge 1$。$\square$

### 3.2 无相位 Weyl 基中的相位和赋值引理

**定理 1（拉格朗日布尔次数界）。**  
对任意含 $t$ 个 $T$ 门的 Clifford+$T$ 分解 $U = e^{i\phi} W C_{\mathrm{in}}$，记其诱导拉格朗日子空间为 $\mathscr{L}_U = (S_{\mathrm{in}}^{-1} \oplus I_{2n})\mathscr{L}_W$，内部自由度 $k = \dim(\ker P \cap \ker L)$，余量 $d := t - s(U)$，则
$$\max_{z \in V \oplus V} \deg_{\mathbb{F}_2}\!\left(f_U|_{z + \mathscr{L}_U}\right) \le d - k.$$
由此，一旦 $\mathfrak{d}(f_U) > 0$，必有 $k \ge 1$ 且
$$\mathcal{T}(U) \ge s(U) + \mathfrak{d}(f_U) + 1.$$

*证明。* 首先对旋转词 $W$ 与 $\mathscr{L}_W$ 证出该界。任取 $q$ 维仿射平面 $\Pi \subset z' + \mathscr{L}_W$ 及对易步集合 $B \subseteq [t]$。落在 $\Pi$ 内且对易步集合恰好为 $B$ 的有效路径满足 $E(x, b) \in \Pi$、$D(x, b) = \mathbf{1} + \mathbf{1}_B$ 及 $b_j = 0$（$j \in B$）。施加 $b_j = 0$ 之前，仿射原像 $E^{-1}(\Pi) \cap D^{-1}(\mathbf{1} + \mathbf{1}_B)$ 若非空则是维数为 $q + k$ 的仿射子空间；再施加 $|B|$ 条线性约束 $b_j = 0$（$j \in B$）后，得到仿射空间 $\mathcal{A}_B \cong \mathbb{F}_2^h$，其中 $h \ge q + k - |B|$（若为空集则贡献 $0$）。

在**无相位 Weyl 基** $W_x = X^a Z^b$ 下，用 $e^{-i\epsilon_j\frac{\pi}{8} H_{p_j}}$ 共轭反对易的 $W_{x_{j-1}}$ 得到 $\frac{1}{\sqrt{2}}(W_{x_{j-1}} - i\epsilon_j H_{p_j} W_{x_{j-1}})$；因此翻转步（$b_j = 1$）恰好乘上因子 $-i\epsilon_j i^{w(p_j)} (-1)^{b_{p_j}\cdot a_{j-1}}$，不存在基乘积带来的额外模 $4$ 进位，而对易步（$j \in B$）乘上 $1$（从而向 $\rho^t R^W_W$ 贡献一个因子 $\rho$）。用 $z \in \mathbb{F}_2^h$ 对 $\mathcal{A}_B$ 作仿射参数化，每位 $b_j(z) = b_{j, 0} \oplus \bigoplus_{r \in S_j} z_r \in \{0, 1\}$ 满足精确模 $4$ 整数同余式：
$$b_j(z) \equiv b_{j, 0} + (1 - 2b_{j, 0})\sum_{r \in S_j} z_r - 2\sum_{r < r' \in S_j} z_r z_{r'} \pmod 4,$$
而所有次数 $\ge 3$ 的进位项均为 $4$ 的倍数，在 $i^{(\cdot)}$ 中恒消去。同样，翻转符号指数 $b_j(z)(b_{p_j}\cdot a_{j-1}(z))$ 在 $\mathbb{F}_2$ 上至多为二次。于是 $\mathcal{A}_B$ 中全体有效路径对 $\sum_{(x, y) \in \Pi} (\rho^t R^W_W)_{y, x}$ 的总贡献具有形式 $(\text{固定单位}) \cdot \rho^{|B|} \sum_{z \in \mathbb{F}_2^h} i^{c\cdot z} (-1)^{Q(z)}$，其中 $c \in \{0, 1\}^h$ 且 $Q : \mathbb{F}_2^h \to \mathbb{F}_2$ 至多二次。

令 $S := \sum_{z \in \mathbb{F}_2^h} i^{c\cdot z} (-1)^{Q(z)} \in \mathbb{Z}[i]$。作变量替换 $z = w \oplus u$ 并利用 $(w_r \oplus u_r) - w_r = u_r - 2w_r u_r$ 得
$$|S|^2 = \sum_{u \in \mathbb{F}_2^h} i^{c\cdot u}(-1)^{Q(u) + Q(0)} \sum_{w \in \mathbb{F}_2^h} (-1)^{B_Q(w, u) + (c \odot u)\cdot w} \in 2^h \mathbb{Z}[i],$$
因为内层 $\mathbb{F}_2^h$ 特征标和必取 $0$ 或 $2^h$。由复共轭在 $\mathbb{Z}[i]$ 中保赋值 $v_\rho$，即得 $v_\rho(S) = v_\rho(|S|^2)/2 \ge h$。记 $\operatorname{amp}(x, b)$ 为路径 $(x, b) \in \mathcal{A}_B$ 对 $(\rho^t R^W_W)_{x + Pb, x}$ 贡献的缩放后 Weyl 路径振幅，计入 $|B|$ 个对易步的 $\rho$ 因子即得 $v_\rho\bigl(\sum_{(x, b) \in \mathcal{A}_B} \operatorname{amp}(x, b)\bigr) \ge |B| + h \ge q + k$（当 $|B| > q + k$ 时平凡成立）。对全部 $B \subseteq [t]$ 求和即得 $v_\rho\bigl(\sum_{(x, y) \in \Pi} (\rho^t R^W_W)_{y, x}\bigr) \ge q + k$。

现在两边同除以 $\rho^d = \rho^{t - s}$。只要 $q > d - k$，就有 $\sum_{\Pi} \rho^s R^W_W \in \rho\,\mathbb{Z}[\zeta_8]$。在 $\mathbb{Z}[\zeta_8]$ 中直接展开得 $(1 - \zeta_8)^2 = \zeta_8(\rho - 2) = \zeta_8 \rho (1 - \rho)$，而 $\zeta_8$ 与 $1 - \rho$ 皆为单位，故 $(\rho)\mathbb{Z}[\zeta_8] = (1 - \zeta_8)^2$；此外 $i - 1 = \rho \zeta_8^3 \in (\rho)\mathbb{Z}[\zeta_8]$，故对一切 $m \in \mathbb{Z}$ 均有 $i^m \equiv 1 \pmod{\rho}$，从而 $\rho^s R^W_W \equiv \rho^s R_W \pmod{\rho\,\mathbb{Z}[\zeta_8]}$。尽管商环 $\mathbb{Z}[\zeta_8]/(\rho)$ 含有幂零元（因 $(1 - \zeta_8)^2 \in (\rho)$），$\rho^s R_W$ 的每个元素都落在 $\mathbb{Z}[\rho]$ 内，因而该和必落入收缩理想
$$(\rho)\mathbb{Z}[\zeta_8] \cap \mathbb{Z}[\rho] = \rho\,\mathbb{Z}[\rho]$$
（若 $x \in \mathbb{Z}[\rho]$ 且 $x = \rho y$，$y \in \mathbb{Z}[\zeta_8]$，则 $y = x/\rho \in \mathbb{Q}(\sqrt{2})$ 是代数整数，故 $y \in \mathcal{O}_{\mathbb{Q}(\sqrt{2})} = \mathbb{Z}[\rho]$）。投射到域 $\mathbb{Z}[\rho]/(\rho) \cong \mathbb{F}_2$ 上，即得对任意满足 $q > d - k$ 的 $q$ 维仿射平面 $\Pi \subset z' + \mathscr{L}_W$ 皆有 $\sum_{\Pi} f_W = 0 \in \mathbb{F}_2$。由布尔函数 ANF 次数的有限差分刻画，立得 $\deg_{\mathbb{F}_2}(f_W|_{z' + \mathscr{L}_W}) \le d - k$ 对一切 $z' \in V \oplus V$ 成立。

最后，辛自同构 $(S_{\mathrm{in}}^{-1} \oplus I_{2n})$ 将 $z' + \mathscr{L}_W$ 双射映至 $z + \mathscr{L}_U$（其中 $z = (S_{\mathrm{in}}^{-1} \oplus I_{2n})z'$），且满足 $f_U((S_{\mathrm{in}}^{-1} x, y)) = f_W(x, y)$，完全保持布尔次数，故 $\max_z \deg_{\mathbb{F}_2}(f_U|_{z + \mathscr{L}_U}) \le d - k$。取 $q = 0$ 得 $d \ge k$，补全引理 1(2)。若 $\mathfrak{d}(f_U) > 0$，则 $d \ge \mathfrak{d}(f_U) + k \ge 1$，故 $t > s(U)$，由引理 1(2) 必有 $k \ge 1$，从而 $t \ge s(U) + \mathfrak{d}(f_U) + 1$。$\square$

**注记 1（未约化厄米平面和估计的反例）。** 在模 $\rho$ 约化之前，不能把未约化平面和直接替换到厄米基 $H_x$：在 $n = 2$ 上取单轴 $p = 3$（按 $a + 4b$ 编码）与 $3$ 维仿射平面 $68 + \langle 34, 204, 3\rangle$，缩放后的厄米和等于 $6$，其赋值 $v_\rho(6) = 2 < 3 = q + k$；而无相位 Weyl 和为 $4 - 4i$，赋值 $v_\rho(4 - 4i) = 5 \ge 3$（见 `verify_lagrangian_degree.py`）。

---

## 4. 余各向同性辛约化、借用辅助不变性与多块基线分离

### 4.1 精确余各向同性提升与借用辅助不变性

**命题 1（分母可加性、余各向同性辛约化与精确余维数恒等式）。**
1. *（分母可加性与顶层可乘性）* 对任意 Clifford+$T$ 幺正算子 $U, V$，
   $$s(U \otimes V) = s(U) + s(V), \qquad f_{U \otimes V}((x_1, x_2), (y_1, y_2)) = f_U(x_1, y_1)\, f_V(x_2, y_2).$$
2. *（余各向同性辛约化）* 设 $\operatorname{supp}(f_U) \subseteq z_0 + \widetilde{C}$，其中 $\widetilde{C} \subset W = \mathbb{F}_2^{2D}$ 是余各向同性子空间，其各向同性根基为 $B = \widetilde{C}^\perp \subseteq \widetilde{C}$，商映射为 $\pi : \widetilde{C} \to \widetilde{C}/B$，且对一切 $w \in \widetilde{C}$ 满足 $f_U(z_0 + w) = F(\pi(w))$。则对任意拉格朗日子空间 $\mathscr{L} \subset W$，$K := \pi(\mathscr{L} \cap \widetilde{C})$ 均为 $\widetilde{C}/B$ 中的拉格朗日子空间；对任意与 $z_0 + \widetilde{C}$ 相交于 $z = z_0 + c$（$c \in \widetilde{C}$）的陪集 $z + \mathscr{L}$，恒有精确等式
   $$\deg_{\mathbb{F}_2}\!\left(f_U|_{z + \mathscr{L}}\right) = \operatorname{codim}_{\mathscr{L}}(\mathscr{L} \cap \widetilde{C}) + \deg_{\mathbb{F}_2}\!\left(F|_{\pi(c) + K}\right)$$
   （零限制经 $\deg 0 = -\infty$ 一并纳入），而对一切与 $z_0 + \widetilde{C}$ 不相交的陪集 $z + \mathscr{L}$，限制 $f_U|_{z + \mathscr{L}}$ 恒为零且次数为 $-\infty$。由此立刻得到 $\mathfrak{d}(f_U) = \mathfrak{d}(F)$。
3. *（推论）* 将 $U$ 与任意**完整顶层支撑恰好为单个仿射拉格朗日陪集**的门 $V$（即 $\operatorname{supp}(f_V) = z_V + \mathscr{L}_V$，$f_V = \mathbf{1}_{z_V + \mathscr{L}_V}$）作张量积，恒满足 $\mathfrak{d}(f_{U \otimes V}) = \mathfrak{d}(f_U)$ 与 $s(U \otimes V) = s(U) + s(V)$。特别地，附带 $a$ 个**借用辅助比特**（$V = I_{2^a}$，其中 $s(I_{2^a}) = 0$ 且 $\operatorname{supp}(f_I) = \Delta_a$）同时保持 $s$ 与 $\mathfrak{d}$ 不变，使定理 1 立即升级为
   $$\mathcal{T}_{\mathrm{borrowed}}(U) \ge s(U) + \mathfrak{d}(f_U) + 1 \qquad (\text{只要 } \mathfrak{d}(f_U) > 0),$$
   而张量乘以 $V = (HT)^h$ 使 $s$ 增加 $+h$ 且保持 $\mathfrak{d}$ 不变。

*证明。* (1) 由 $R_{U \otimes V} = R_U \otimes R_V$ 以及 $\rho$ 是唯一分解整环 $\mathbb{Z}[\rho]$ 中的素元，逐元素乘积的最小 $v_\rho$ 具可加性，从而 $s(U \otimes V) = s(U) + s(V)$ 且模 $\rho$ 顶层相乘。(2) 由 $(\mathscr{L} + \widetilde{C})^\perp = \mathscr{L} \cap B$ 得 $\dim(\mathscr{L} \cap \widetilde{C}) = D - \dim B + \dim(\mathscr{L} \cap B)$，故 $\dim K = D - \dim B = \frac{1}{2}\dim(\widetilde{C}/B)$ 且 $K$ 各向同性，因而是拉格朗日子空间。分解 $\mathscr{L} = (\mathscr{L} \cap \widetilde{C}) \oplus D'$ 并在 $D'$ 上取坐标 $y_1, \dots, y_q$（$q = \operatorname{codim}_{\mathscr{L}}(\mathscr{L} \cap \widetilde{C})$），则在 $x \in \mathscr{L} \cap \widetilde{C}$ 上有 $f_U(z + x + y) = \bigl(\prod_{i=1}^q (1 + y_i)\bigr) F(\pi(c) + \pi(x))$。因 $\pi|_{\mathscr{L} \cap \widetilde{C}}$ 存在进入 $\mathscr{L} \cap \widetilde{C}$ 的线性右逆，变量分离即得精确次数之和。取 $\mathscr{L} = \pi^{-1}(K)$ 可达 $\operatorname{codim} = 0$，证毕 $\mathfrak{d}(f_U) = \mathfrak{d}(F)$。(3) 对 $\widetilde{C} = W_{\mathrm{data}} \oplus \mathscr{L}_V$ 与 $B = \{0\} \oplus \mathscr{L}_V$ 应用 (1)–(2) 即得。$\square$

*模型区分说明：* 借用辅助要求完整幺正算子在相差全局相位意义下严格作用于 $U \otimes I_{2^a}$（允许辅助比特与外部系统任意纠缠）；而清洁辅助电路 $V(|\psi\rangle|0\rangle^{\otimes a}) = (U|\psi\rangle)|0\rangle^{\otimes a}$ 对正交子块不作约束，不在 $U \otimes I_{2^a}$ 的覆盖范围内。无受限 Clifford+$T$ 综合包含无 Hadamard 电路，而专用于无 Hadamard 清洁辅助电路的下界（如 Mazumder [Maz26] 的 $6m + 1$ 各向同性下界）依赖无内部 Hadamard 门，不适用于允许任意交错 Clifford 的通用电路。

### 4.2 多块 $C^{r_i - 1}Z$ 拉格朗日次数与对标准基线的线性分离

**定理 2（多块 $C^{r_i - 1}Z$ 拉格朗日次数与基线分离）。**  
对任意 $r \ge 3$，$C^{r-1}Z = \operatorname{diag}((-1)^{x_1 \cdots x_r})$ 满足 $s = 2(r - 2)$、$\nu_{\mathrm{stab}} = r$，且约化顶层布尔函数（将 $\{a = a'\}$ 按 $c = b + b'$ 约化后）为 $\mathbb{F}_2^{2r}$ 上的 $F^{(r)}(a, c) = \mathbf{1}_{a \ne 0} + a \cdot c \pmod 2$。对任意 $m \ge 1$ 个满足 $r_1, \dots, r_m \ge 3$ 的块及乘积 $F_m = \prod_{i=1}^m F^{(r_i)}(a_i, c_i)$，恒有
$$\mathfrak{d}(F_m) = m.$$
由此，对任意借用辅助 Clifford+$T$ 实现（并在满足 Giles–Selinger 行列式判据时无辅助可实现）：
1. 对 $U_{m, 2m} = \mathrm{CCZ}^{\otimes m} \otimes (HT)^{2m}$（对一切 $m \ge 1$ 无辅助可实现，在 $3m + 1 \ge 4$ 比特上 $\det(U_{m, 2m}) = (\det \mathrm{CCZ}^{\otimes m})^2 (\det(HT)^{2m})^{2^{3m}} = +1$）：有 $(s, \nu_{\mathrm{stab}}, \mathfrak{d}) = (4m, 3m + 2, m)$，从而
   $$\mathcal{T}_{\mathrm{borrowed}}\!\left(\mathrm{CCZ}^{\otimes m} \otimes (HT)^{2m}\right) \ge 5m + 1,$$
   随 $m$ 线性超越 `sde`（$4m$）、幺正稳定子零度（$3m + 2$；Jiang–Wang [JW23]）、$T$-归一化 Choi 二进单调量（$4m$，对应 Beverland 等 [BCG+20, 附录 A.10.1] 中的未归一化二进单调量 $s/2 = 2m$），以及归一化通道鲁棒性 / 魔性容量基线（$\le 4m + O(1)$：每个 $\mathrm{CCZ}$ 可由 Jones [Jon13] 的 $4$-$T$ 自适应稳定子小工具实现，将每个 $|T\rangle$ 替换为其鲁棒性 $\mathcal{R}(|T\rangle) = \sqrt{2}$ 的最优稳定子准概率分解即得 $\mathcal{R}_*(\mathrm{CCZ}) \le (\sqrt{2})^4 = 4$；而由于带符号旋转置换在零均值周围张成整个 $\mathbb{R}^{3 \times 3}$，任意单比特幺正通道均落在 $24$ 个单比特 Clifford 通道的实仿射包内且具一致有界 $\ell_1$-范数 $C_1$；由 Seddon–Campbell [SC19] 中通道鲁棒性 / 魔性容量的张量次可乘性，$T$-归一化对数 $\log_2 \mathcal{R}_*(U_{m, 2m}) / \log_2 \sqrt{2}$ 至多为 $4m + 2\log_2 C_1 = 4m + O(1)$）。
2. 对纯多体块 $(C^{r-1}Z)^{\otimes m}$（$r \ge 4$，对**一切 $m \ge 2$** 均无辅助可实现，因 $\det((C^{r-1}Z)^{\otimes m}) = (-1)^{m \cdot 2^{(m-1)r}} = +1$；仅 $m = 1$ 时需 $1$ 个借用辅助比特，因为在宽度 $r \ge 4$ 上 $\det(C^{r-1}Z) = -1$ 且任何全局相位均无法消除该障碍：若 $U$ 与 $zU$ 均为 $\mathbb{Z}[\zeta_8, 1/\sqrt{2}]$-值幺正矩阵，则 $zI = (zU)U^\dagger$ 亦具环中元素故 $z \in \mathbb{Q}(\zeta_8)$，但修正宽度 $r \ge 4$ 上的行列式 $-1$ 要求 $z^{2^r} = -1$，即 $z$ 为本原 $2^{r+1}$ 次单位根，这在 $\mathbb{Q}(\zeta_8)$ 中不可能，而张量并入一个恒等辅助比特即可将行列式平方为 $+1$）：
   $$\mathcal{T}_{\mathrm{borrowed}}\!\left((C^{r-1}Z)^{\otimes m}\right) \ge (2r - 3)m + 1,$$
   无需附加 $(HT)^h$ 即以 $\Omega(m)$ 线性同时超越 `sde`（$(2r - 4)m$）、`nullity`（$rm$）以及 $T$-归一化 Choi 二进单调量（$(2r - 4)m$）。

*证明。*
- **单块 $C^{r-1}Z$（$r \ge 3$）的 Walsh 推导：** 记 $D = \operatorname{diag}((-1)^{g(x)})$，其中 $g(x) = \prod_{q=1}^r x_q$。共轭得 $D W_{(a, b)} D^\dagger = W_{(a, b)}\operatorname{diag}((-1)^{g(x) + g(x \oplus a)})$，故 $a' \ne a$ 时 $R^W_{(a', b'), (a, b)} = 0$。当 $a = 0$ 时 $R^W_{(0, b'), (0, b)} = \delta_{b, b'}$。当 $a \ne 0$ 时，$g(x) \oplus g(x \oplus a) = 1$ 当且仅当 $x \in \{\mathbf{1}, \mathbf{1} \oplus a\}$（恰好两点），记 $c := b \oplus b'$ 则
  $$R^W_{(a, b'), (a, b)} = 2^{-r}\sum_{x \in \mathbb{F}_2^r} (-1)^{g(x) + g(x \oplus a) + c\cdot x} = \delta_{c, 0} - 2^{1-r}\bigl((-1)^{\mathbf{1}\cdot c} + (-1)^{(\mathbf{1}\oplus a)\cdot c}\bigr) = \delta_{c, 0} - 2^{2-r}(-1)^{\mathbf{1}\cdot c}\,\mathbf{1}_{a\cdot c = 0}.$$
  乘以 $i^{w(a, b') - w(a, b)}$ 后所有非零元均为实数（因 $w(a, b') - w(a, b) \equiv a \cdot c \equiv 0 \pmod 2$）。对 $r \ge 3$，$2^{2-r} = \rho^{-2(r-2)}$，故 $s = 2(r - 2)$，被保持的 Pauli 恰为 $a = 0$（$\nu_{\mathrm{stab}} = 2r - r = r$），且 $\rho^s R \bmod \rho = \mathbf{1}_{a = a'}\mathbf{1}_{a \ne 0}\mathbf{1}_{a\cdot(b + b') = 0}$。对 $\{a = a'\}$ 商去根基 $\{a = a' = 0, b = b'\}$ 即得 $F^{(r)}(a, c) = \mathbf{1}_{a \ne 0}(1 + a \cdot c) = \mathbf{1}_{a \ne 0} + a \cdot c \pmod 2$。
- **$W = HT$ 的全 $h$ 推导：** 在基 $(I, X, Z, Y)$ 下，$W I W^\dagger = I$，$W Z W^\dagger = X$，$W X W^\dagger = \frac{1}{\sqrt{2}}(Z - Y)$，$W Y W^\dagger = \frac{1}{\sqrt{2}}(-Y - Z)$，于是
  $$R_W = \begin{pmatrix} 1 & 0 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & \rho^{-1} & 0 & -\rho^{-1} \\ 0 & -\rho^{-1} & 0 & -\rho^{-1} \end{pmatrix}, \qquad M_W = (\rho R_W)\bmod\rho = \begin{pmatrix} 0 & 0 & 0 & 0 \\ 0 & 0 & 0 & 0 \\ 0 & 1 & 0 & 1 \\ 0 & 1 & 0 & 1 \end{pmatrix} = \mathbf{1}_{\{Z, Y\}}(y)\,\mathbf{1}_{\{X, Y\}}(x).$$
  因为 $\{X, Y\} \cap \{Z, Y\} = \{Y\}$ 大小为奇数 $1$，$M_W^2 = M_W$ 是精确的 $\mathbb{F}_2$-幂等矩阵。由归纳法，对**一切** $h \ge 1$ 均有 $(\rho^h R_W^h) \bmod \rho = M_W^h = M_W \ne 0$，证得 $s(W^h) = h$，且 $\operatorname{supp}(f_{W^h})$ 恰为单个仿射拉格朗日陪集 $(X, Z) + \operatorname{span}\{(Z, 0), (0, X)\}$。此外对一切 $h \ge 2$，列 $X, Y$ 具有分母 $\rho^h \ge 2 > 1$，而列 $Z$ 满足 $W^h Z (W^h)^\dagger = W^{h-1} X (W^{h-1})^\dagger$，分母为 $\rho^{h-1} \ge \rho > 1$，故仅 $I$ 被保持，$\nu_{\mathrm{stab}}(W^h) = 2$（$\forall h \ge 2$）。由 $s$（命题 1）与 $\nu_{\mathrm{stab}}$ 的可加性，在 $U_{m, 2m}$ 上得 $(s, \nu_{\mathrm{stab}}) = (4m, 3m + 2)$。
- **$\mathfrak{d}(F_m) = m$ 的证明（独立横断子、对偶辛 $2$-环配对与显式外移位展开）：** 对任意拉格朗日子空间 $K \subset \bigoplus_{i=1}^m \mathbb{F}_2^{2r_i}$ 及块子集 $I \subseteq [m]$，坐标投影到 $I$ 的核各向同性地落在 $I^c$ 内，故 $I$ 上坐标泛函的联合秩满足 $\operatorname{rank}_K(I) \ge \sum_{i \in I} r_i \ge |I|$。对 $m$ 归纳选取每块一个的线性无关坐标泛函 $\ell_1, \dots, \ell_m \in K^*$（$m = 1$ 平凡）：若存在非空真子集 $I \subsetneq [m]$ 紧绷（$\operatorname{rank}_K(I) = |I|$），则在 $I$ 内归纳，再将 $K^*$ 商去 $\operatorname{span}(I)$（此时对一切 $J \subseteq I^c$ 仍有 $\operatorname{rank}_{K^*/\operatorname{span}(I)}(J) = \operatorname{rank}_K(I \cup J) - |I| \ge |J|$）并对 $I^c$ 归纳；否则每个非空真子集均有余量 $\ge 1$，任选第 $1$ 块中一个非零坐标泛函 $\ell_1$ 并商去 $\ell_1$ 后，其余每个子集的秩至多降 $1$，从而保持 $\{2, \dots, m\}$ 上的秩条件，归纳完成。

  在所有此类独立横断子中，极大化 $a$-块集合 $A \subseteq [m]$（取 $\ell_j = a_{j, s_j}$）相对于 $c$-块集合 $C = [m] \setminus A$（取 $\ell_i = c_{i, s_i}$）的基数 $|A|$。对任意 $i \in C$ 与任意 $s \in [r_i]$，若 $a_{i, s}|_K \notin \operatorname{span}\{\ell_j : j \ne i\}$，则用 $a_{i, s}$ 替换 $\ell_i$ 保持线性无关且使 $|A|$ 增 $1$，矛盾。故在 $K$ 上 $a_{i, s} = \sum_{j \ne i} A_{is, j}\ell_j$，即 $\alpha_{is} := a_{i, s} + \sum_{j \ne i} A_{is, j}\ell_j \in K^\circ$。因 $K$ 为拉格朗日子空间，$K^\circ$ 在对偶辛形式 $\Omega^*$ 下各向同性；不同块的坐标泛函配对恒零，故对不同 $i, j \in C$ 配对 $\alpha_{is}$ 与 $\alpha_{jt}$ 得 $[s = s_i] A_{jt, i} = [t = s_j] A_{is, j}$。取 $t = s_j$ 强制所有 $s \ne s_i$ 满足 $A_{is, j} = 0$，而取 $s = s_i, t = s_j$ 得对称 $2$-环 $A_{is_i, j} = A_{js_j, i}$：若 $A_{is_i, j} = 1$，则同时将 $(\ell_i, \ell_j)$ 替换为 $(a_{is_i}, a_{js_j})$ 会把对应的 $2 \times 2$ 变换矩阵变为可逆的 $\left(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\right)$，使 $|A|$ 增 $2$，矛盾。因此极大横断子处，每个 $c$-块的全部 $a$-坐标**仅依赖于 $\{\ell_j : j \in A\}$**。

  现取 $m$ 维子空间 $S \subset K$ 使 $t_k := \ell_k|_S$（$k = 1, \dots, m$）构成 $S^*$ 的基，并令 $e_1, \dots, e_m \in \bigoplus_{k=1}^m \mathbb{F}_2^{2r_k}$ 为**外空间**基向量，各自仅翻转第 $k$ 块中 $\ell_k$ 的共轭坐标（对 $j \in A$ 翻转 $c_{j, s_j}$，对 $i \in C$ 翻转 $a_{i, s_i}$）。在 $v \in S$ 上构造逐块外差分之积：
  $$G(v) := \prod_{k=1}^m \bigl(F^{(r_k)}(v_k) + F^{(r_k)}(v_k + e_k)\bigr) = \sum_{I \subseteq [m]} F_m\!\left(v + z_I\right) \pmod 2, \qquad z_I := \sum_{k \in I} e_k.$$
  在 $v = (t_1, \dots, t_m) \in S$ 处计算各因子：对 $j \in A$，$F^{(r_j)}(v_j) + F^{(r_j)}(v_j + e_j) = a_{j, s_j} = t_j$；对 $i \in C$，记 $u_{s_i}$ 为第 $s_i$ 单位向量，则
  $$F^{(r_i)}(a_i, c_i) + F^{(r_i)}(a_i + u_{s_i}, c_i) = \mathbf{1}_{a_i \ne 0} + \mathbf{1}_{a_i + u_{s_i} \ne 0} + a_i \cdot c_i + (a_i + u_{s_i}) \cdot c_i = c_{i, s_i} + \mathbf{1}_{a_i \in \{0, u_{s_i}\}} = t_i + \phi_i(t_A),$$
  其中 $\phi_i(t_A) := \mathbf{1}_{a_i(t_A) \in \{0, u_{s_i}\}}$ **仅依赖于 $t_A = (t_j)_{j \in A}$**。于是
  $$G(t_1, \dots, t_m) = \left(\prod_{j \in A} t_j\right) \cdot \prod_{i \in C} \bigl(t_i + \phi_i(t_A)\bigr)$$
  在 $S \cong \mathbb{F}_2^m$ 上仅于**唯一点** $t_j = 1$（$j \in A$）、$t_i = 1 + \phi_i(\mathbf{1}_A)$（$i \in C$）处取 $1$。对全体 $v \in S$ 求和得
  $$1 = \sum_{v \in S} G(v) = \sum_{I \subseteq [m]} \left(\sum_{v \in S} F_m(z_I + v)\right) \pmod 2,$$
  故至少存在一个外移位 $z_I$ 满足 $\sum_{v \in S} F_m(z_I + v) = 1 \in \mathbb{F}_2$，迫使 $\deg_{\mathbb{F}_2}(F_m|_{z_I + K}) \ge \deg_{\mathbb{F}_2}(F_m|_{z_I + S}) = m$。取 $K = \{a_i = 0\}$ 给出匹配上界 $m$。结合命题 1 与定理 1 即证得 (1) 与 (2)。$\square$

---

## 5. $3$ 比特 CCZ 最短分解刚性与通用精确 $3$ 阶短词排除

### 5.1 $3$ 比特 CCZ 的刚性

**命题 2（$3$ 比特 CCZ 刚性——唯一性与最短词穷举分类）。**
1. *（$n = 3$ 上直至右乘 Clifford 的唯一性）* 任意满足 $s(U) = 2$ 且 $f_U = f_{\mathrm{CCZ}}$ 的 $3$ 比特 Clifford+$T$ 幺正算子 $U$，在右乘 Clifford 意义下均等价于 $\mathrm{CCZ}$（即落入左陪集 $\mathrm{CCZ}\cdot\mathcal{C}_3$）。
2. *（最短词穷举分类；`verify_lagrangian_degree.py`）* 与 Gosset–Kliuchnikov–Mosca–Russo [GKMR14] 已知最小 $T$-计数 $7$ 相吻合，深度至 $7$ 的精确分支定界穷举（各深度存活状态数：$1, 63, 3906, 27132, 22008, 7602, 5040, 5040$）证出：**全部 $5{,}040$ 个最短（$7$ 门）正规形有序无符号 Pauli 轴词**（吸收 Clifford 与符号约定；在 $\operatorname{Sp}(6, \mathbb{F}_2)$ 中稳定对角 $Z$-拉格朗日子空间 $\{a = 0\}$ 的 $10{,}752$ 元 Siegel 抛物子群——阶 $|\mathrm{GL}_3(\mathbb{F}_2)|\cdot 2^6 = 168 \cdot 64 = 10{,}752$——作用下分为 $30$ 条轨道）均满足 $(t, k, \operatorname{rank} P) = (7, 4, 3)$，且全部 $7$ 条旋转轴两两对易。

*命题 2(1) 证明。* 写 $2 R_{y, x} = A_{y, x} + B_{y, x}\rho$（$A_{y, x}, B_{y, x} \in \mathbb{Z}$），将列范数平方和 $\sum_y R_{y, x}^2 = 1$ 对 $\mathbb{Q}(\sqrt{2})$ 的两个实嵌入取平均，得 $\sum_y (A_{y, x}^2 + 2 B_{y, x}^2) = 4$。对每个 $a \ne 0$，$f_{\mathrm{CCZ}}$ 已有 $4$ 个奇数项（$A_{y, x}^2 \ge 1$），耗尽全部预算 $4$，迫使该 $4$ 项满足 $A_{y, x} = \pm 1, B_{y, x} = 0$ 且其余元素全为 $0$。因此每个 $a \ne 0$ 陪集 $(a, *)$ 被保持，由正交性 $a = 0$ 对角代数 $\operatorname{span}\{Z^b\}$ 亦被保持。于是 $U$ 置换计算基射线（至多差相位）；保持全部 $a \ne 0$ 平移迫使该置换必为平移 $X^c$。剥去 $X^c$ 后，每个 $U X^a U^\dagger$ 均支撑在满足 $a \cdot b = 0$ 的 $(a, b)$ 上（故 $i^{w(a, b)} = \pm 1$ 为实数），从而 $U$ 在相差全局相位意义下是满足 $s = 2 > 0$ 的实对角布尔相位门 $\operatorname{diag}((-1)^{g(x)})$，迫使 $g(x) = x_1 x_2 x_3 + (\text{次数} \le 2)$，即 $U \in \mathrm{CCZ}\cdot\mathcal{C}_3$。$\square$

### 5.2 通用精确 $3$ 阶布尔相位短词排除定理

**定理 3（通用精确 $3$ 阶相位短词排除）。**  
设 $U = \operatorname{diag}((-1)^{g(x)})$ 是任意 $n$ 比特布尔相位幺正算子，其代数正规形具有**精确次数 $\deg_{\mathbb{F}_2}(g) = 3$**（允许任意二次/一次项及任意借用辅助 $U \otimes I_{2^a}$），记其有效稳定子零度 $d := \nu_{\mathrm{stab}}(U) \ge 3$。则
$$\mathcal{T}_{\mathrm{borrowed}}(U) \ge \nu_{\mathrm{stab}}(U) + 3.$$

*证明。*
1. *（两阶段根基剥离与列平坦性）* 先用对角 Clifford $D_{\le 2}$ 剥去 $g$ 初始的所有二次与一次项（常数项归入全局相位），余下非零齐次三次布尔多项式 $g_3$（精确 $3$ 阶）。定义 $\mathbb{F}_2$ 上的有限差分算子 $D_u f(x) := f(x + u) + f(x) \pmod 2$，记其对称三线性极化为 $B_a(u, v) := D_a D_u D_v g_3$，$h_a := \operatorname{rank}_{\mathbb{F}_2}(B_a)$，线性根基 $R_0 := \{a \in \mathbb{F}_2^n : h_a = 0\}$，令 $d := n - \dim R_0$（下文即证 $d = \nu_{\mathrm{stab}}(U)$）。选取可逆二元矩阵 $A \in \mathrm{GL}_n(\mathbb{F}_2)$ 将标准非活跃子空间 $R_0' := \{0\}^d \times \mathbb{F}_2^{n-d}$ 映至 $R_0$，并施加对应的 CNOT Clifford 实现代换 $g_3'(x') := g_3(A x')$。因布尔 ANF 中 $(x'_i)^2 = x'_i$，该线性代换可能生成涉及对齐后根基坐标 $R_0'$ 的新 $\le 2$ 阶项（例如在 $x_1 = a, x_2 = b + d, x_3 = c + d, x_4 = d$ 下 $x_1(x_2 x_3 + x_2 x_4 + x_3 x_4) \mapsto a b c + a d$），但三线性极化的根基已严格对齐 $R_0'$（无任何三次单项式含后 $n - d$ 个坐标）。再施加**第二个对角 Clifford $D'_{\le 2}$** 清除全部新生成的一次与二次项！所得纯齐次 $3$ 阶多项式 $\tilde{g}_3$ **仅依赖**前 $d$ 个活跃坐标 $\mathbb{F}_2^d$，其余 $n - d + a$ 个比特严格作用为恒等算子。两阶段 Clifford 约化均保持 $\mathcal{T}_{\mathrm{borrowed}}$ 与 $\nu_{\mathrm{stab}}$；因 $\tilde{g}_3 \ne 0$ 为 $3$ 阶，必有 $d \ge 3$。在约化后的活跃空间 $\mathbb{F}_2^d$ 上记 $\tilde{B}_a(u, v) := D_a D_u D_v \tilde{g}_3$ 与 $\tilde{h}_a := \operatorname{rank}_{\mathbb{F}_2}(\tilde{B}_a)$：对每个活跃平移 $a \in \mathbb{F}_2^d$，$Q := D_a \tilde{g}_3$ 是交错形式为 $\tilde{B}_a$、根基为 $R_a := \ker(\tilde{B}_a)$ 的二次布尔函数；对归一化 Walsh 和取模平方将其差分变量求和归约至根基 $R_a$（$|\widehat{Q}(\xi)|^2 = 2^{-d}\sum_{z \in R_a}(-1)^{Q(z) + Q(0) + \xi \cdot z}$），因而其 Walsh 支承为 $R_a^\perp$ 的一个大小为 $2^{\tilde{h}_a}$ 的仿射陪集，使列 $(a, b)$ 恰含 $2^{\tilde{h}_a}$ 个等幅值 $2^{-\tilde{h}_a / 2}$ 的非零 PTM 元素（有理且平坦）。由于活跃根基平凡（$\mathbb{F}_2^d$ 上 $\tilde{h}_a = 0 \iff a = 0$），约化后 $n$ 比特门保持的 Pauli 恰为 $R_0' \times \mathbb{F}_2^n$（证出 $\nu_{\mathrm{stab}}(U) = 2n - (2n - d) = d$）；同时 $\tilde{B}_a a = 0$ 迫使对一切 $a \in \mathbb{F}_2^d$ 均有 $\tilde{h}_a \le d - 1$，故 $s(U) = \max_{a \in \mathbb{F}_2^d} \tilde{h}_a \le d - 1 < d$。
2. *（秩夹逼）* 反设存在最短借用辅助分解 $U \otimes I_{2^a} = e^{i\phi} W C_{\mathrm{in}}$，门数 $t \le d + 2$，轴矩阵 $P \in \mathbb{F}_2^{2(n+a) \times t}$ 之秩为 $r := \operatorname{rank}(P)$，张成 $S := \operatorname{span}(P)$。任意 $y \in S^\perp$ 与 $W$ 的每条轴均对易，故 $W H_y W^\dagger = H_y$，表明 $S^\perp$ 含于 $U \otimes I_{2^a}$ 的输出 Pauli 保持子空间 $Z_{\mathrm{active}}^\perp$ 内。取辛正交补得 $Z_{\mathrm{active}} \subseteq S$，故 $r \ge d$。又因 $t \ge r \ge d > s$，引理 1(2) 迫使 $k = \dim(\ker P \cap \ker L) \ge 1$，故 $\dim\ker P \ge 1$ 且 $r \le t - 1 \le d + 1$。
3. *（全对易轴情形——包含 $r = d$ 时 $S = Z_{\mathrm{active}}$ 各向同性）* 设 $L = 0$，则 $S$ 各向同性。由 $Z_{\mathrm{active}} \subseteq S \subseteq Z_{\mathrm{active}}^\perp$，每条轴的活跃 $X$-分量皆零（$S \subseteq Z_{\mathrm{active}} \oplus V_{\mathrm{inactive}}$），且 $S$ 在 $V_{\mathrm{inactive}}$ 上的投影各向同性。施加仅作用于非活跃比特的 Clifford $C_{\mathrm{inact}}$（在步骤 1 两阶段约化后与 $U \otimes I_{2^a}$ 严格对易）可将全部轴同时映入 $Z_{\mathrm{total}} = Z_{\mathrm{active}} \oplus Z_{\mathrm{inactive}}$。
4. *（模 $8$ 自正交性）* 此时全部轴对角（$H_{p_j} = Z^{z_j}$，列 $z_j$ 组成秩 $r$ 矩阵 $Z_P \in \mathbb{F}_2^{(n+a) \times t}$），$W$ 对角，故 $C_{\mathrm{in}} = e^{-i\phi} W^\dagger (U \otimes I_{2^a})$ 亦为对角 Clifford。在相差全局相位意义下，$W$ 施加相位 $\exp\bigl(i\frac{\pi}{4}\sum_{j=1}^t \epsilon_j (z_j \cdot x \bmod 2)\bigr)$。利用精确整数多项式恒等式
   $$z_j \cdot x \bmod 2 = \frac{1 - \prod_{u: (z_j)_u = 1}(1 - 2x_u)}{2} = \sum_u (z_j)_u x_u - 2\sum_{u < v} (z_j)_u (z_j)_v x_u x_v + 4\sum_{u < v < w} (z_j)_u (z_j)_v (z_j)_w x_u x_v x_w - \cdots,$$
   以 $\pi/4$ 为单位在模 $8$ 下将总相位指数与 $4\tilde{g}_3(x)$ 加对角 Clifford 相位（$2 \cdot \text{一次} + 4 \cdot \text{二次}$）逐项比对：一次系数须模 $2$ 为零，二次系数须模 $4$ 为零。因 $\epsilon_j \equiv 1 \pmod 2$，得对任意 $u$ 有 $\sum_{j=1}^t (z_j)_u \equiv 0 \pmod 2$ 且对任意 $u < v$ 有 $\sum_{j=1}^t (z_j)_u (z_j)_v \equiv 0 \pmod 2$。因此 $Z_P$ 的 $r$ 维行空间在 $\mathbb{F}_2^t$ 中全自正交，迫使 $r \le t - r$，即 $t \ge 2r \ge 2d \ge d + 3 > d + 2$（因 $d \ge 3$），矛盾。
5. *（非对易轴情形）* 若 $L \ne 0$，步骤 3 排除 $r = d$，故 $d + 1 \le r \le t - 1 \le d + 1$，锁死 $r = d + 1 = t - 1$ 且 $t = d + 2 \ge 5$。由此 $\dim\ker P = 1$，记 $\ker P = \{0, u\}$（$u \ne 0$）；因 $k \ge 1$，有 $u \in \ker L$，且 $L^{\mathsf t} u = (L + P^{\mathsf t} J P)u = 0$。
6. *（无理性迫使 $u = \mathbf{1}$）* 记扩大后的 Pauli 相空间为 $\widetilde{V} := \mathbb{F}_2^{2(n+a)}$。剥离 $C_{\mathrm{in}}$ 保持 $R_W$ 的有理性与列平坦性。任取输入 $x \in \widetilde{V}$，能够贡献到对角元 $(R_W)_{x, x}$ 的**候选路径仅有两条**，即 $b = 0$ 与 $b = u$。零翻转路径 $b = 0$ 恒有效，其反对易权重 $w_0(x) = \sum_{j=1}^t [x, p_j] \equiv [x, P\mathbf{1}] \pmod 2$。若 $P\mathbf{1} \ne 0$，则在整张仿射超平面 $H_1 := \{x \in \widetilde{V} : [x, P\mathbf{1}] = 1\}$ 上 $w_0(x)$ 为奇数，使 $b = 0$ 向有理元素 $(R_W)_{x, x}$ 贡献 $2^{-w_0(x)/2} = 2^{-(w_0(x)+1)/2}\sqrt{2}$（一个非零有理数乘以 $\sqrt{2}$）。于是 $b = u$ 必须在整个 $H_1$ 上有效，要求对一切 $i \in \operatorname{supp}(u)$ 与一切 $x \in H_1$ 均有 $D_i(x, u) = [x, p_i] + (Lu)_i = [x, p_i] = 1$，迫使对所有 $i \in \operatorname{supp}(u)$ 都有 $p_i = P\mathbf{1}$。由 $\dim\ker P = 1$ 且 $Pu = 0$，必有 $|\operatorname{supp}(u)| = 2$，记 $u = e_a + e_b$（$a < b$）且 $p_a = p_b$。于是 $Lu = 0$ 迫使对一切 $a < c < b$ 有 $[p_a, p_c] = L_{ca} = (Lu)_c = 0$，两条相同的 $T$-旋转轴可滑移相邻并合并为一个 Clifford 门，与 $t$ 最小性矛盾。故必有 $P\mathbf{1} = 0$，迫使 $u = \mathbf{1}$ 且 $L\mathbf{1} = L^{\mathsf t}\mathbf{1} = 0$。
7. *（偶权像与平坦性迫使 $L = 0$）* 由 $\ker P = \{0, \mathbf{1}\}$，$P^{\mathsf t} J$ 在 $\widetilde{V}$ 上的像恰为整个偶权子空间 $(\ker P)^\perp = \{v \in \mathbb{F}_2^t : |v| \equiv 0 \pmod 2\}$。因 $L \ne 0$，取 $i \in [t]$ 使 $L e_i \ne 0$；由 $L^{\mathsf t}\mathbf{1} = 0$，权重 $w := |L e_i| \ge 2$ 为偶数（且 $i \notin \operatorname{supp}(L e_i)$）。若 $w \ge 4$ 则任选 $j \in \operatorname{supp}(L e_i)$，若 $w = 2$ 则任选 $j \notin \operatorname{supp}(L e_i) \cup \{i\}$（由 $t \ge 5$ 可行）。取 $x \in \widetilde{V}$ 满足 $P^{\mathsf t} J x = v := e_i + e_j$：
   - 路径 $b = 0$ 有效且反对易权重为 $|v| = 2$；其唯一配对路径 $b' = \mathbf{1}$ 要求对全部 $r \in [t]$ 有 $v_r = 1$（因 $L\mathbf{1} = 0$），这在 $2 < t$ 时失败。故 $|(R_W)_{x, x}| = \rho^{-2}$。
   - 路径 $b = e_i$ 因 $D_i(x, e_i) = v_i = 1$ 而有效，其反对易向量 $v + L e_i$ 的权重在 $w \ge 4$ 时为 $w' = w \ge 4$，在 $w = 2$ 时为 $w' = 4$；两种情形皆满足 $2 < w' \le t - 1 < t$（$w \ge 4$ 时 $(v + L e_i)_j = 0$ 且 $j \ne i$；$w = 2$ 时 $w' = 4 \le t - 1$ 至少留下一个 $k \notin \{i, j\} \cup \operatorname{supp}(L e_i)$ 满足 $(v + L e_i)_k = 0$ 且 $k \ne i$）。因此其唯一配对路径 $b' = e_i \oplus \mathbf{1}$ 在该坐标处被禁，得出 $|(R_W)_{x + p_i, x}| = \rho^{-w'}$（由 $e_i \notin \ker P$ 知 $p_i \ne 0$）。
   于是 $R_W$ 的第 $x$ 列含两个幅值严格不等的非零元素 $\rho^{-2} > \rho^{-w'}$，与列平坦性矛盾。故必有 $L = 0$，退回步骤 3–4，证毕。$\square$

**推论 1（相互作用 1D 三体链与 2D 三角 SPT 贴片的精确综合 $T$-计数下界）。**
1. *（1D 三体开链）* 对 $D_n := \prod_{j=1}^{n-2} \mathrm{CCZ}_{j, j+1, j+2}$（$n \ge 5$），$\det(D_n) = +1$（无辅助可实现）且 $\nu_{\mathrm{stab}}(D_n) = n$，从而 $\mathcal{T}_{\mathrm{borrowed}}(D_n) \ge n + 3$（而 $D_4 = \operatorname{diag}((-1)^{(x_1 + x_4)x_2 x_3})$ Clifford 等价于 $\mathrm{CCZ} \otimes I$，$\nu_{\mathrm{stab}}(D_4) = 3$）。证明：若 $a \in R_0$（即 $B_a = 0$），则对一切 $2 \le j \le n - 1$ 均有 $(B_a)_{j-1, j+1} = a_j = 0$（因 $x_{j-1} x_j x_{j+1}$ 是唯一含 $x_{j-1} x_{j+1}$ 的三次项），进而 $(B_a)_{2, 3} = a_1 + a_4 = 0 \implies a_1 = a_4 = 0$（因 $n \ge 5 \implies 4 \le n - 1$）以及 $(B_a)_{n-2, n-1} = a_{n-3} + a_n = 0 \implies a_n = a_{n-3} = 0$（因 $n - 3 \ge 2$），故 $R_0 = \{0\}$。
2. *（小型 2D 三角 SPT 贴片；`verify_round3_physics.py`，全部满足 $\det = +1$）* 在 $w \times h$ 顶点网格上，将每个角点为 $a = (i, j)$、$b = (i+1, j)$、$c = (i, j+1)$、$d = (i+1, j+1)$ 的方格（开贴片取 $0 \le i \le w - 2, 0 \le j \le h - 2$；周期环面坐标按模 $(w, h)$ 认同）沿对角线 $bc$ 剖分为两个三角面 $\{a, b, c\}$ 与 $\{b, c, d\}$，构成 $3$-一致超图 $H = (V, E_3)$ 及对角相位幺正算子 $D_H := \prod_{e \in E_3} \mathrm{CCZ}_e$。精确稳定子零度给出：$2 \times 3$ 开贴片（$4$ 面，$(s, \nu) = (4, 6)$）$\implies \mathcal{T}_{\mathrm{borrowed}}(D_H) \ge 9$；$3 \times 3$ 开贴片（$8$ 面，$(8, 9)$）$\implies \mathcal{T}_{\mathrm{borrowed}}(D_H) \ge 12$；$3 \times 3$ 环面（$18$ 面，$(4, 6)$）$\implies \mathcal{T}_{\mathrm{borrowed}}(D_H) \ge 9$；$3 \times 4$ 开贴片（$12$ 面，$(10, 12)$）$\implies \mathcal{T}_{\mathrm{borrowed}}(D_H) \ge 15$。

---

## 6. 连续保真度近似、$2^m \times 2^m$ 双嵌入张量子式分离与弱 SWAP 下界

### 6.1 连续角度与纠缠保真度下界

对任意 $n$ 比特目标幺正算子 $U$（允许任意连续角度）及任意 $p \in (0, 1]$，定义 **Pauli 列覆盖数**
$$K_U(p) := \max_{x \in \mathbb{F}_2^{2n}} \min\left\{|S| : S \subseteq \mathbb{F}_2^{2n},\; \sum_{y \in S} (R_U)_{y, x}^2 \ge p\right\}.$$

**命题 3（连续纠缠保真度 $T$-计数下界）。**  
设 $V$ 是任意含 $t$ 个 $T$ 门的同宽（或借用辅助 $V \otimes I_{2^a}$，对应目标 $U \otimes I_{2^a}$）Clifford+$T$ 幺正算子，以纠缠保真度 $F_e := |\operatorname{Tr}(U^\dagger V) / 2^n|^2$ 逼近 $U$，且 $\eta := 2\sqrt{2 - 2\sqrt{F_e}} < 1$。则
$$t \ge \left\lceil \log_2 K_U(1 - \eta^2) \right\rceil.$$
特别地：
- 若 $R_U$ 存在一条平坦列包含 $2^s$ 个平方幅值为 $2^{-s}$ 的元素，则 $K_U(1 - \eta^2) \ge \lceil 2^s(1 - \eta^2)\rceil$，从而 $t \ge s + \log_2(1 - \eta^2)$（当 $U$ 为精确 Clifford+$T$ 目标且 $s = \operatorname{sde}_\rho(R_U)$ 时严格取等 $K_U(1 - \eta^2) = \lceil 2^s(1 - \eta^2)\rceil$，因为双嵌入平均列范数平方和将每列支撑大小均限制在 $\le 2^s$）；
- 对连续角 $3$-体 Ising 梯子 $U_{\mathrm{lad}} = \prod_{j=1}^m e^{-i\theta_j Z_{A_j} Z_{B_j} Z_{B_{j+1}}}$，每条 Pauli 列 $x$ 的平方权重分布均为其反对易生成元子集 $I(x) \subseteq [m]$ 上的乘积分布 $\prod_{j \in I(x)} \{\cos^2(2\theta_j), \sin^2(2\theta_j)\}$（各生成元标签线性无关，故全部 $2^{|I(x)|}$ 个候选标签互不相同，凡 $\sin(2\theta_j) = 0$ 或 $\cos(2\theta_j) = 0$ 时零权标签被舍弃），其覆盖数在 $I(x) = [m]$（于 $x = \prod_{j=1}^m X_{A_j}$ 处取到）达到最大，从而 $K_{U_{\mathrm{lad}}}(1 - \eta^2)$ 精确等于 $\prod_{j=1}^m \{\cos^2(2\theta_j), \sin^2(2\theta_j)\}$ 的覆盖数。

*证明。* 对全局相位 $e^{i\phi}$ 优化后，归一化 Hilbert–Schmidt 距离为 $\epsilon := 2^{-n/2}\|U - e^{i\phi} V\|_F = \sqrt{2 - 2\sqrt{F_e}}$。对任意厄米 Pauli $H_x$，两项三角不等式给出 $2^{-n/2}\|U H_x U^\dagger - V H_x V^\dagger\|_F \le 2\epsilon = \eta$，故每列 $x$ 满足 $\|r_x(V) - r_x(U)\|_2 \le \eta$。选取在 $K_U(1 - \eta^2)$ 中达到最大值的列 $x^* \in \mathbb{F}_2^{2n}$。因每个 $T$ 门至多将算子的 Pauli 支撑翻倍，$t$ 个 $T$ 门在 $R_V$ 的第 $x^*$ 列产生的支撑 $S$ 满足 $|S| \le 2^t$。于是 $\sum_{y \notin S} (R_U)_{y, x^*}^2 \le \|r_{x^*}(V) - r_{x^*}(U)\|_2^2 \le \eta^2$，迫使 $\sum_{y \in S} (R_U)_{y, x^*}^2 \ge 1 - \eta^2$，从而 $2^t \ge |S| \ge K_U(1 - \eta^2)$。对精确目标且 $s = \operatorname{sde}_\rho(R_U)$ 时的平坦列等式：写 $\rho^s R_{y, x} = A_{y, x} + \rho B_{y, x}$（$A_{y, x}, B_{y, x} \in \mathbb{Z}$），对 $\mathbb{Q}(\sqrt{2})$ 的两个实嵌入平均列正交性得 $\sum_y (A_{y, x}^2 + 2 B_{y, x}^2) = 2^s$，故每列支撑至多含 $2^s$ 个元素；而任意支撑大小 $\le 2^s$ 的概率分布中最大的 $k$ 个原子质量之和至少为 $k / 2^s$，与平坦列下界 $\lceil 2^s(1 - \eta^2)\rceil$ 精确匹配。对 Ising 梯子，每增加一个反对易生成元都把每个权重 $p$ 拆分为 $p\cos^2(2\theta_j)$ 与 $p\sin^2(2\theta_j)$，这不可能增大前 $k$ 大原子质量之和，因而不降低覆盖数。$\square$

### 6.2 双嵌入 $2^m \times 2^m$ 张量子式分离与单嵌入弱 SWAP 下界

对 $n$ 比特的任意二分 $A|B$，将未缩放 PTM $R_U$ 展平为矩阵 $A_{\mathrm{full}}$，元素定义为 $(A_{\mathrm{full}})_{(y_A, x_A), (y_B, x_B)} := (R_U)_{(y_A, y_B), (x_A, x_B)}$。由向量化 $U \otimes \bar{U}$ 与局域正交 Pauli 基变换，若 $U$ 的归一化 Choi 态具 Schmidt 权重 $\lambda_i$，则 $A_{\mathrm{full}}$ 的奇异值为 $(2^n \sqrt{\lambda_i \lambda_j})_{i, j}$。固定矩阵 $A$ 为 $A_{\mathrm{full}}$ 或其某个固定坐标子矩阵，记 $\sigma : \mathbb{Q}(\sqrt{2}) \to \mathbb{Q}(\sqrt{2})$ 为伽罗瓦共轭 $\sigma(\rho) = -\rho$。在命题 4 全程中，$s$、$s'$、$D_{I, J} = \det(A[I, J])$ 与 $N_j$ 均指代这同一对固定矩阵 $(A, \sigma(A))$：$s$ 与 $s'$ 分别表示 $A$ 与 $\sigma(A)$ 的奇异值，$e_j(s^2)$ 为 $s^2$ 的第 $j$ 阶初等对称多项式，$N_j$ 计数 $A$ 的非零 $j \times j$ 子式个数。

**命题 4（Cauchy–Binet 双嵌入子式不等式与 $2^m \times 2^m$ 线性分离）。**
1. *（Cauchy–Binet 与代数范数整除性）* 对任意含 $t$ 个 $T$ 门的 Clifford+$T$ 幺正算子 $U$ 及任意子式阶数 $j \ge 1$，
   $$E_j := \sqrt{e_j(s^2)\, e_j({s'}^2)} \ge \sum_{D_{I, J} \ne 0} |D_{I, J}\, \sigma(D_{I, J})| \ge \sum_{D_{I, J} \ne 0} 2^{v_2(|D_{I, J}\sigma(D_{I, J})|)} \ge N_j\, 2^{-jt}.$$
   由此，凡 $N_j > 0$（等价于 $1 \le j \le \operatorname{rank} A$）即有 $t \ge \frac{1}{j}\log_2(N_j / E_j)$；且对任意非零 $j \times j$ 子式 $D_{I, J}$ 有 $t \ge -\frac{1}{j}\log_2|D_{I, J}\,\sigma(D_{I, J})|$。
2. *（经 $2^m \times 2^m$ 张量子式实现 $8m$ 对比 $6m$ 的严格线性分离）* 在显式 $2$ 比特 $8$-$T$ 证人 $U_*$ 上（按 $a + 4b$ 编码的正旋转轴序列 `2, 8, 3, 1, 11, 12, 8, 15`；见 `verify_lagrangian_degree.py`），$R_{U_*}$ 的每个非零单元素乘积范数均满足 $|R_{yx}\,\sigma(R_{yx})| \ge 4/256 = 2^{-6}$（最强标量下界仅为 **$6$**），而 $2 \times 2$ 子矩阵 $M := A[\{10, 14\}, \{11, 14\}] = \frac{1}{16}\left(\begin{smallmatrix} 8 & -5 \\ -3 & 2 \end{smallmatrix}\right)$（行列按 $I, X, Z, Y$ 顺序编码为 $4y + x$）满足 $\det M = 1/256 = 2^{-8}$，达到 **$8$**（紧贴 `sde` 与精确代价）。在 $m$ 个张量副本 $U_*^{\otimes m}$ 上，最强标量乘积范数下界仅为 $6m$（注意该 $8m$ 对比 $6m$ 的分离针对的是标量单元素乘积范数下界，而 `sde` 在 $U_*^{\otimes m}$ 上本身已达到 $8m$；此外在 $m = 2$ 上，对同时变号等价下的 $1{,}307$ 个规范非零乘积对代表元 $(A_{rc}A_{r'c'}, A_{rc'}A_{r'c})$ 穷举全部 $854{,}778$ 个允许重复的无序二元组合确认，**仅使用绝对乘积范数不等式时**，双副本 $2 \times 2$ 子式所能给出的最强门数下界为 $15$，最小缩放分子范数为 $4$；而命题 4(1) 相应的 $2$-进赋值下界 $D\,\sigma(D) \in 2^{-2t}\mathbb{Z}$ 则已可达到 $16$，例如取行 $(10,10),(14,14)$ 与列 $(11,11),(14,14)$ 的 $2 \times 2$ 子矩阵 $\frac{1}{256}\left(\begin{smallmatrix} 64 & 25 \\ 9 & 4 \end{smallmatrix}\right)$，其行列式为 $31/2^{16}$；见 `verify_thermodynamic_floquet.py`），而位于 $A^{\otimes m} | B^{\otimes m}$ 展平指标集 $\{10, 14\}^m \times \{11, 14\}^m$ 处的 **$2^m \times 2^m$ 张量幂子式** $M^{\otimes m}$ 给出
   $$|\det(M^{\otimes m})| = (2^{-8})^{m \cdot 2^{m-1}} = 2^{-4m \cdot 2^m} \implies t \ge -\frac{1}{2^m}\log_2|\det(M^{\otimes m})\,\sigma(\det(M^{\otimes m}))| = 8m.$$
3. *（双嵌入微扰稳定性）* 记 $w := \sigma_{\min}(M) = (\sqrt{26} - 5)/16$，则 $\sigma_{\min}(M^{\otimes m}) = w^m$。若某个 Clifford+$T$ 幺正算子 $V$ 在同一指标集 $\{10, 14\}^m \times \{11, 14\}^m$ 处的 $2^m \times 2^m$ 展平子矩阵 $M_V$ **同时**满足 $\|M_V - M^{\otimes m}\|_{\mathrm{op}} \le \alpha w^m$ 与 $\|\sigma(M_V) - M^{\otimes m}\|_{\mathrm{op}} \le \alpha w^m$（$0 \le \alpha < 1$；这是一项双嵌入接近假设，不由物理保真度单独蕴含），则
   $$t(V) \ge 8m - 2\log_2(1 + \alpha).$$

*证明。* (1) 由 Cauchy–Binet，$e_j(s^2) = \sum_{I, J} D_{I, J}^2$ 且 $e_j({s'}^2) = \sum_{I, J} \sigma(D_{I, J})^2$；Cauchy–Schwarz 给出 $E_j \ge \sum |D_{I, J}\,\sigma(D_{I, J})|$。因 $A$ 的每个元素落在 $\rho^{-t}\mathbb{Z}[\rho]$ 内，每个 $j \times j$ 子式满足 $D_{I, J} \in \rho^{-jt}\mathbb{Z}[\rho]$，故其代数范数 $D_{I, J}\,\sigma(D_{I, J}) \in 2^{-jt}\mathbb{Z}$。对任意非零整数 $N$ 有 $|N| \ge 2^{v_2(|N|)} \ge 1$，从而 $|D_{I, J}\,\sigma(D_{I, J})| \ge 2^{v_2(|D_{I, J}\sigma(D_{I, J})|)} \ge 2^{-jt}$。(2) 直接由 $\det(M^{\otimes m}) = (\det M)^{m \cdot 2^{m-1}}$ 与 $M$ 的有理性（$\sigma(M) = M$）得出。(3) 由 Weyl 奇异值微扰不等式，$M_V$ 与 $\sigma(M_V)$ 的每个奇异值均落在 $[(1 - \alpha) s_i(M^{\otimes m}), (1 + \alpha) s_i(M^{\otimes m})]$ 内（因 $\alpha < 1$，所有奇异值严格为正，故 $\det M_V \ne 0$）。在两个嵌入下将全部 $2^m$ 个奇异值相乘得 $2^{-2^m t(V)} \le |\det M_V \cdot \det\sigma(M_V)| \le (1 + \alpha)^{2 \cdot 2^m} 2^{-8m \cdot 2^m}$，取 $-\frac{1}{2^m}\log_2$ 即证毕。$\square$

**命题 5（集体弱交换的单嵌入物理误差下界）。**  
设 $A, B$ 各含 $m \ge 1$ 个量子比特（$d = 2^m$），令 $V = e^{-i\theta\,\mathrm{SWAP}_{A, B}}$ 且 $\Delta := |\sin(2\theta)| / \sqrt{2} > 0$。对任意含 $t$ 个 $T$ 门的 Clifford+$T$ 幺正算子 $W$，若其演化列 $x = (Z_{A_1}, I_B)$ 仅在**物理嵌入下**以欧氏列误差 $\eta < \Delta$ 逼近 $V$（对 $\sigma(R_W)$ 不作任何假设），令 $R := 2^{2m - 1}$ 与 $r := \lceil R(1 - \eta^2 / \Delta^2)\rceil$，则
$$t \ge \log_2 r + \log_2 \frac{1}{\Delta + \eta}.$$

*证明。* 利用 $\mathrm{SWAP}_{A, B} = d^{-1}\sum_{Q \in \mathcal{P}_m} Q \otimes Q$（无相位厄米 $m$ 比特 Pauli），展开得 $V(Z_{A_1} \otimes I_B)V^\dagger = \cos^2\theta\,(Z_{A_1} \otimes I_B) + \sin^2\theta\,(I_A \otimes Z_{B_1}) - i\sin\theta\cos\theta\,[\mathrm{SWAP}_{A, B}, Z_{A_1} \otimes I_B]$。由于 $[Q, Z_{A_1}] \ne 0$ 当且仅当 $Q$ 的第 $1$ 比特位于 $\{X, Y\}$（$[X, Z] = -2iY$，$[Y, Z] = +2iX$），定义双射 $Q \mapsto \tilde{Q}$ 为在第 $1$ 比特上互换 $X \leftrightarrow Y$（其余比特 $2, \dots, m$ 不变）并设符号 $\varepsilon(Q_1) := -1$（$Q_1 = X$），$+1$（$Q_1 = Y$）。将输出 Pauli $(Q_A, Q_B)$ 限制到两者第 $1$ 比特均属于 $\{X, Y\}$ 的 $R \times R$ 子块，消去 $\cos^2\theta$ 与 $\sin^2\theta$ 项，恰好留下一枚乘以 $\frac{\sin(2\theta)}{d}$ 的 $R \times R$ 带符号置换矩阵：
$$B_V = \frac{\sin(2\theta)}{d}\sum_{\substack{Q \in \mathcal{P}_m \\ Q_1 \in \{X, Y\}}} \varepsilon(Q_1)\, |\tilde{Q}\rangle\langle Q|, \qquad \|B_V\|_F^2 = R \cdot \frac{\sin^2(2\theta)}{d^2} = \frac{\sin^2(2\theta)}{2} = \Delta^2,$$
其全部 $R$ 个奇异值均等于 $\Delta / \sqrt{R}$（已在 `verify_lagrangian_degree.py` 中对 $m = 1, 2, 3$ 作完整带符号矩阵核验）。令 $B_W$ 为 $R_W$ 第 $x$ 列的同一 $R \times R$ 投影，则 $\|B_W - B_V\|_F \le \eta$ 且 $\|B_W\|_F \le \Delta + \eta$。关键在于：$R_W$ 在 $\mathbb{Q}(\sqrt{2})$ 上正交，施加伽罗瓦共轭 $\sigma$ 保持正交性，因此 $\sigma(R_W)$ 的每列自动具有单位欧氏范数，从而无条件满足 $\|\sigma(B_W)\|_F \le 1$。

- *经 $r \times r$ 子式推导：* 由 Eckart–Young，$\eta^2 \ge \|B_W - B_V\|_F^2 \ge (R - \operatorname{rank} B_W)\Delta^2 / R$，故 $r' := \operatorname{rank}(B_W) \ge r$。因 $\sigma$ 是 $\mathbb{Q}(\sqrt{2})$ 的域自同构，$\operatorname{rank}(\sigma(B_W)) = r'$。任选 $B_W$ 的一个非零 $r' \times r'$ 子式 $D$，由 Cauchy–Binet 与 AM–GM 得 $|D|^2 \le \prod_{i=1}^{r'} s_i(B_W)^2 \le (\|B_W\|_F^2 / r')^{r'} \le ((\Delta + \eta)^2 / r')^{r'}$ 及 $|\sigma(D)|^2 \le \prod_{i=1}^{r'} s_i(\sigma(B_W))^2 \le (\|\sigma(B_W)\|_F^2 / r')^{r'} \le (1 / r')^{r'}$，于是 $2^{-r' t} \le |D\,\sigma(D)| \le ((\Delta + \eta) / r')^{r'}$，即得 $t \ge \log_2 r' + \log_2\frac{1}{\Delta + \eta} \ge \log_2 r + \log_2\frac{1}{\Delta + \eta}$。
- *（与一阶元素计数的等价性）* 同样的下界也可直接由一阶计数推出：若 $B_W$ 含 $K$ 个非零元素 $c_1, \dots, c_K$，则 $B_V$ 至少有 $R - K$ 个元素被置零故 $K \ge r$，且 Cauchy–Schwarz 给出 $K 2^{-t} \le \sum |c_j \sigma(c_j)| \le \|B_W\|_F \|\sigma(B_W)\|_F \le \Delta + \eta$。因此命题 5 是一项货真价实的单嵌入联合秩-精度界，而非仅高阶子式独有的优势。$\square$

---

## 7. 资源模型区分与诚实适用边界

**表 1：** 资源模型区分与严格适用边界。

| 成果族群 | 计费资源与允许操作 | 已严证下界 | 严格边界 / 不作宣称之处 |
|---|---|---|---|
| **1. 精确 Pauli 路径次数（第 3、5 节）** | 无辅助、无测量 Clifford+$T$ 代价 $\mathcal{T}(U)$（第 2 节；任意全局 Clifford 免费；涵盖无 Hadamard 电路） | $\mathcal{T}(U) \ge s + \mathfrak{d}(f_U) + 1$（$\mathfrak{d} > 0$）；精确 $3$ 阶布尔相位门（$\deg_{\mathbb{F}_2} g = 3$）满足 $\mathcal{T}(U) \ge \nu_{\mathrm{stab}} + 3$ | 精确矩阵实现须在精确环代表元上满足 Giles–Selinger 行列式判据（$n = 1$: $\zeta_8^k$；$n = 2$: $i^k$；$n = 3$: $\pm 1$；$n \ge 4$: $+1$）；$s$ 属 $2$-adic 不变量（不连续）。专用于无 Hadamard 清洁辅助的下界（[Maz26], $6m + 1$）依赖该限制条件 |
| **2. 借用辅助多块分离（第 4–5 节）** | 无测量全局幺正 $U \otimes I_{2^a}$（至多差全局相位），代价 $\mathcal{T}_{\mathrm{borrowed}}(U)$（第 2 节；允许任意有限 $a$ 借用辅助） | 同样适用 $s, \mathfrak{d}$ 与 $3$ 阶下界；$\mathcal{T}_{\mathrm{borrowed}}(\mathrm{CCZ}^{\otimes m} \otimes (HT)^{2m}) \ge 5m + 1$（无辅助，$m \ge 1$）；$\mathcal{T}_{\mathrm{borrowed}}((C^{r-1}Z)^{\otimes m}) \ge (2r - 3)m + 1$（$r \ge 4$，$\forall m \ge 2$ 无辅助；$m = 1$ 需 $1$ 辅助） | 要求完整全局算子作用于 $U \otimes I_{2^a}$（至多差全局相位）；**不覆盖**一般清洁辅助（$V\lvert\psi, 0\rangle = U\lvert\psi\rangle\lvert 0\rangle$）、魔态注入或自适应测量 |
| **3. 连续门近似与张量子式（第 6 节）** | 任意连续目标 $U$；以纠缠保真度 $F_e$ 或列误差 $\eta$ 逼近的 Clifford+$T$ 算子 $V$ | 保真度 $\eta = 2\sqrt{2 - 2\sqrt{F_e}} < 1$：$t \ge \lceil\log_2 K_U(1 - \eta^2)\rceil$；支撑 $2^s$ 平坦列：$t \ge s + \log_2(1 - \eta^2)$；$2^m \times 2^m$ 双嵌入子式 $t \ge 8m - 2\log_2(1 + \alpha)$（$0 \le \alpha < 1$）；单嵌入弱 SWAP（$m \ge 1$，列误差 $\eta < \Delta$）：$t \ge \log_2 r + \log_2\frac{1}{\Delta + \eta}$ | 逼近器本身仍为 Clifford+$T$ 门电路；平坦列中的 $s$ 是支撑指数（仅在精确目标条件下等于 $\operatorname{sde}_\rho$）；命题 4(3) 要求双嵌入接近性（不由物理 $F_e$ 单独蕴含）；弱 SWAP 假设欧氏列误差 $\eta < \Delta$；非一般含噪通道下界 |

*（关于相互作用自旋系统的精确热力学极限 Floquet 斜率律及近似稳定子秩 $\chi_\delta$ 体积律下界，详见姊妹篇一 [CRG-I]。）*

**后续开放问题：**
1. *将拉格朗日次数推广至清洁辅助模型：* 在允许内部 Hadamard 门的前提下，检验清洁辅助综合 $V|\psi, 0\rangle = (U|\psi\rangle)|0\rangle$ 是否仍存在类似的布尔次数障碍。
2. *更高阶布尔相位（$\deg_{\mathbb{F}_2} g \ge 4$）：* 当相位导数不再二次、均匀列平坦性破缺时，如何将定理 3 的短词排除机制推广至 $4$ 阶及更高阶布尔相位门。
3. *单嵌入高阶子式分离：* 确定在仅给定物理嵌入逼近误差（不对 $\sigma(M_V)$ 施加双嵌入接近条件）时，是否存在严格超越全部一阶元素界的高阶 PTM 子式下界。

---

## 8. 可复现精确机器验证账本

全部**五套互补验证程序**均存放在 `../code/`，强制执行 `if not __debug__: raise RuntimeError("run without -O")`，在 `python3 -B -W error` 下均以退出码 `0`、空标准错误输出通过，并在 `python3 -B -W error -O` 下抛出 `RuntimeError: run without -O` 中止。

*依赖与算术透明说明：* `verify_floquet_fixed_point.py` 通过可移植相对路径 `Path(__file__).resolve().parent` 从 `jiuling_audit_xingche_thm.py` 导入 $\mathbb{F}_2$ 与拉格朗日辅助函数（其余脚本互相独立）。在 `verify_lagrangian_degree.py` 中，全部证书断言采用精确整数/有理算术（包括对 $135$-拉格朗日 CCZ 次数直方图的显式断言、精确 `Fraction`/取整弱 SWAP 摘要，以及对 $m = 1, 2, 3$ 部分 SWAP 子块的完整**带符号**矩阵恒等检查），仅 `spectra()` 将浮点用于打印诊断摘要，且其多块测试覆盖 $(HT)^{m+2}$ 而定理 2 已解析证明全部 $h \ge 1$。在 `jiuling_audit_xingche_thm.py` 中，$50$ 组 Pauli 路径测试检验拉格朗日维数与各向同性（不测 `sde`），$380$ 组随机试验检验所选子空间上的局部极大横断子导数证人（显式对称环互换由 `verify_floquet_fixed_point.py` 单独施压测试），约化提升校验使用模型辅助拉格朗日子空间。`verify_thermodynamic_floquet.py`（在姊妹篇一物理检验之外，在 $\mathbb{Z}[\sqrt{2}]$ 中对同时变号等价下的 $1{,}307$ 个规范非零乘积对代表元穷举全部 $854{,}778$ 个允许重复的无序二元组合，认证仅使用绝对乘积范数不等式时双副本 $2 \times 2$ 子式所能给出的最强门数下界 $= 15$，而相应的 $2$-进赋值下界已可达到 $16$）全程仅使用 Python 任意精度整数、纯 `Fraction` 外包区间、溢出守护的 `int64` Walsh 变换与 SymPy 精确多项式（AST 核验：零浮点字面量、零 `Decimal`、零容差、零 `math.inf`）。

**表 2：** 冻结的精确验证脚本与 SHA-256 摘要（电路综合与子式线）。

| 脚本 | 耗时 | 本篇对应精确核验范围 | SHA-256 |
|---|---:|---|---|
| [`../code/verify_lagrangian_degree.py`](../code/verify_lagrangian_degree.py) | ~11 s | $16{,}932$ 组高斯相位和、$500$ 条词 / $1{,}449{,}768$ 张平面、$2$ 比特厄米反例（`6` vs. `4-4i`）、断言 $135$-拉格朗日 CCZ 直方图 `{1:15,2:56,3:64}`、$300$ 次跨块攻击、$5{,}040$ 条 CCZ $7$ 门正规形词（$k = 4$）、$C^{r-1}Z$、1D 开链 $n = 3..12$、$6.88 \times 10^9$ 个 $C^3Z$ $4$ 阶子式、$2$ 比特 $8$-$T$ 证人（`det = 1/256`）、完整**带符号** $m = 1..3$ 部分 SWAP 矩阵检验与精确 `Fraction` 弱 SWAP 摘要 | `3ee7be82bfaf9f12a3a48950718323e7b03650da03aadf121400d42b64ec9a16` |
| [`../code/jiuling_audit_xingche_thm.py`](../code/jiuling_audit_xingche_thm.py) | ~2 s | $400$ 组仿射重参数化相位和、$50$ 组 Pauli 路径拉格朗日维数/各向同性检验、穷举 $135/135$（$m = 1$）+ $380$ 组对抗 $m = 2..4$ 局部极大横断子证人检验、$40/40$ 全空间余维数恒等式（含借用辅助与模型辅助拉格朗日）检验 | `01363eaeb2afe2a0d9a04c7c842a1f399423a659941fe84c207fbe3824c33850` |
| [`../code/verify_floquet_fixed_point.py`](../code/verify_floquet_fixed_point.py) | ~1 s | 针对定理 2 对偶辛 $2$-环配对证明的显式对称环耦合 $m = 2, 3, 4$ 环互换压力测试（另含姊妹篇一单块 Floquet 核验） | `f66d45dcd7ce811340aa92137a6d4bf8d86477277120ffad29a9fac948d2d2da` |
| [`../code/verify_round3_physics.py`](../code/verify_round3_physics.py) | ~60 s | 推论 1(2) 中全部 $4$ 个 2D 三角 SPT 贴片的精确 `sde`、$\nu_{\mathrm{stab}}$ 与显式 $\det = +1$ 断言（另含姊妹篇一有限宽 Floquet 与堆砌核验） | `24322401d082e3ed19125cb87ee826e5fad2b9be08eec9678a585b4d5f06efdc` |
| [`../code/verify_thermodynamic_floquet.py`](../code/verify_thermodynamic_floquet.py) | ~8 s | 命题 4(2) 仅使用绝对乘积范数不等式时双副本 $2 \times 2$ 子式所能给出的最强门数下界 $= 15$（对同时变号等价下的 `1,307` 个规范非零乘积对代表元穷举全部 `854,778` 个允许重复的无序二元组合，最小缩放分子范数 `4`，附 $\mathbb{Z}[\sqrt{2}]$ 乘/范数/减法算术锚点；相应的 $2$-进赋值下界已可达 `16`；另含姊妹篇一热力学 Floquet 与 $\chi_\delta$ 核验） | `17c4c34619e392f923f951081287a64a6d22f1dd3b2c074ed902fd0f6fa60b18` |

---

## 附录 A：两项独立的连续态纠缠展望

本附录记录伴随电路综合主线浮现的两项独立连续态纠缠结论，分别连接算术张量几何 [ATG26] 与渐近多方纠缠理论。

### A.1 经 $3$ 副本图态基变换证明的稳定子 Crofton 恒等式

经局域 Clifford 变换将任意 $n$ 比特纯稳定子态 $|\phi\rangle$ 约化为图态 $|\Gamma\rangle = 2^{-n/2}\sum_{x \in \mathbb{F}_2^n} (-1)^{\frac{1}{2} x^{\mathsf t} \Gamma x} |x\rangle$。在 $|\Gamma\rangle^{\otimes 3}$ 上，对每个格点的三份副本施加可逆局域二元基变换 $(x_1, x_2, x_3) = (u \oplus v, u \oplus v \oplus w, u \oplus w)$（等价于 $111u + 110v + 011w$，其在 $\mathbb{F}_2$ 上的 $3 \times 3$ Gram 矩阵为 $1 \oplus \left(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\right)$）。$\Gamma$ 的每条边 $(i, j)$ 变换为 $(-1)^{u_i u_j + v_i w_j + w_i v_j}$，从而在寄存器 $u$ 上因式分解出一份独立的 $|\Gamma\rangle$，并在 $(v, w)$ 上留下二分图态 $2^{-n}\sum_{v, w} (-1)^{v^{\mathsf t} \Gamma w} |v, w\rangle$。再对**第三寄存器（$w$-层）**施加局域 Hadamard 变换 $H^{\otimes n}$，将 $(-1)^{v^{\mathsf t} \Gamma w}$ 傅里叶变换为精确无符号阿贝尔码态 $|C_\Gamma\rangle = 2^{-n/2}\sum_v |v, \Gamma v\rangle$，彻底绕开 $2$ 副本 Bell 基下的去符号细节。每一步都是各格点三副本上的局域幺正变换；因此对算术张量几何归一化下定义在整个 $d$ 维欧氏平坦空间上的任意普通谱系 $H$（局域幺正不变且在格点合并下可加），均有 $2 H(\phi) = H(C_\Gamma)$ 且每个二分割满足 $2 S_A(\phi) = S_A(C_\Gamma)$（利用稳定子态平坦割谱）。应用算术张量几何（OpenAI，`OAI:Arithmetic-tensor-geometry-December-11-2026` [ATG26]，附录 A，定理 A.1，式 (A.1)，第 92 页；高斯割系数为 $\sqrt{2\pi}/2 = \sqrt{\pi/2}$）并消去两侧因子 $2$，即得精确稳定子 Crofton 恒等式：
$$H(\phi; x) = \sqrt{\frac{\pi}{2}}\,\mathbb{E}_{g \sim \mathcal{N}(0, I_d)} \int_{\mathbb{R}} S_{\{i : g\cdot x_i > u\}}(\phi)\, du.$$

### A.2 全割等秩多方态的初等强逆保真度界

对 $p \in \{3, 4\}$ 方及维数为 $d = q + 2$（$q \ge 1$）的局域字母表 $\{0, 1, \dots, q, *\}$，定义归一化均匀态
$$|X\rangle := \frac{1}{\sqrt{p + \binom{p}{2} q}} \left(\sum_{a=1}^p |*\rangle_a |0\rangle^{\otimes (p-1)} + \sum_{1 \le a < b \le p} \sum_{i=1}^q |i\rangle_a |i\rangle_b |0\rangle^{\otimes (p-2)}\right) \in (\mathbb{C}^d)^{\otimes p}.$$
跨任意非平凡二分割 $S | S^c$，上述 $q + 2$ 项（“激发在 $S$ 内”、“激发在 $S^c$ 内”以及跨割配对的每个 $i \in [1, q]$）在两侧两两正交，故**每个非平凡二分割秩皆等于 $d$**（与 $|\mathrm{GHZ}_d\rangle$ 完全相同，但 Schmidt 谱不必一致且在各割上并不全部一致——例如在 $p = 4, q = 2$ 处，平衡 $2|2$ 割的未归一化平方 Schmidt 权重为 $(4, 4, 4, 4)$ 与 $|\mathrm{GHZ}_4\rangle$ 相同，而 $1|3$ 割的权重为不均匀的 $(1, 9, 3, 3)$）。

现令 $|\Phi\rangle = \sum_{\alpha=1}^\chi (L_1^{(\alpha)} \otimes \cdots \otimes L_p^{(\alpha)}) |X\rangle^{\otimes l} \in (\mathbb{C}^{d^l})^{\otimes p}$ 为作用在 $|X\rangle^{\otimes l}$ 上至多 $\chi$ 个局域线性（SLOCC）滤波器的任意归一化相干叠加，记其与 $|\mathrm{GHZ}_{d^l}\rangle = |\mathrm{GHZ}_d\rangle^{\otimes l}$ 的平方保真度为 $F := |\langle \mathrm{GHZ}_{d^l} | \Phi \rangle|^2$。赋予字母权重 $w(0) = 0, w(i) = 1, w(*) = 2$，则 $|X\rangle$ 的每一项总权皆为 $2$，故每个 $l$ 副本基元组总权为 $2l$，从而至少有一方 $a \in [p]$ 看到的权重 $\le 2l/p$。对任意 $z \in (0, 1)$，单方长度为 $l$ 且权重 $\le 2l/p$ 的串个数至多为 $D := [(1 + qz + z^2) z^{-2/p}]^l$。对每方 $a$，将所有 $\chi$ 条分支下全部低权串的像取线性张成，其维数 $\le \chi D$，定义秩 $\le \chi D$ 的局域正交投影算子 $\Pi_a$。由于局域投影 $\Pi_1, \dots, \Pi_p$ 两两对易且 $|\Phi\rangle$ 落在它们像子空间的线性张成（等价于并投影 $\bigvee_{a=1}^p \Pi_a$）内，而 $|\mathrm{GHZ}_{d^l}\rangle$ 的每个单方约化态都是最大混合态 $I_{d^l}/d^l$，并界给出 $F \le \sum_{a=1}^p \langle \mathrm{GHZ}_{d^l} | \Pi_a | \mathrm{GHZ}_{d^l} \rangle \le p \chi D / d^l$。对 $|\Phi\rangle$ 取 $k$ 次张量幂 $|\Phi\rangle^{\otimes k}$（至多 $\chi^k$ 条分支，平方保真度 $F^k$），开 $k$ 次方根并令 $k \to \infty$ 消去前因子 $p$，即得
$$F \le \min\{1,\, \chi\,\gamma_p^l\}, \qquad \gamma_p := \inf_{0 < z < 1} \frac{1 + qz + z^2}{d\, z^{2/p}} < 1$$
（严格小于 $1$，因 $f(z) := (1 + qz + z^2) / (d\, z^{2/p})$ 满足 $f(1) = 1$ 且自然对数导数为正：$f'(1)/f(1) = 1 - 2/p > 0$）。这一初等切片计数论证与 CVZ 支撑泛函 [CVZ18] 紧密相关，且不同于 Bugár 与 Vrana [BV23, BV24] 所研究的概率 LOCC 误差指数。

---

## 参考文献

- **[ATG26]** OpenAI, *Arithmetic tensor geometry*，OpenAI Math Release 预印本 `OAI:Arithmetic-tensor-geometry-December-11-2026`（2026 年 12 月 11 日），附录 A（阿贝尔码的高斯割公式），定理 A.1，式 (A.1)，第 92 页。
- **[BCG+20]** M. Beverland, E. Campbell, M. Howard, and V. Kliuchnikov, *Lower bounds on the non-Clifford resources for quantum computations*, Quantum Sci. Technol. **5**, 035009 (2020), `arXiv:1904.01124`.
- **[BV23]** D. Bugár and P. Vrana, *Explicit error bounds for entanglement transformations between sparse multipartite states*, `arXiv:2309.11429` (2023).
- **[BV24]** D. Bugár and P. Vrana, *Error exponents for entanglement transformations from degenerations*, `arXiv:2409.01130` (2024).
- **[CRG-I]** Coglib 课题组，《相互作用自旋系统的精确热力学极限 2-进 Floquet 复杂度与体积律近似稳定子秩》，姊妹篇一，2026。
- **[CVZ18]** M. Christandl, P. Vrana, and J. Zuiddam, *Universal points in the asymptotic spectrum of tensors*, Proc. 50th ACM STOC (2018); J. Amer. Math. Soc. **36**, 31–79 (2023), `arXiv:1709.07851`.
- **[GKMR14]** D. Gosset, V. Kliuchnikov, M. Mosca, and V. Russo, *An algorithm for the $T$-count*, Quantum Inf. Comput. **14**, 1261–1276 (2014), `arXiv:1308.4134`.
- **[GS13]** B. Giles and P. Selinger, *Exact synthesis of multiqubit Clifford+$T$ circuits*, Phys. Rev. A **87**, 032332 (2013), `arXiv:1212.0506`.
- **[Jon13]** C. Jones, *Low-overhead constructions for the fault-tolerant Toffoli gate*, Phys. Rev. A **87**, 022328 (2013), `arXiv:1212.5069`.
- **[JW23]** J. Jiang and X. Wang, *Lower bound for the $T$ count via unitary stabilizer nullity*, Phys. Rev. Applied **19**, 034052 (2023), `arXiv:2103.09999`.
- **[Maz26]** A. R. Mazumder, *Exact $T$-counts of CCZ layers from an isotropy bound*, `arXiv:2610.01024` (2026).
- **[SC19]** J. R. Seddon and E. T. Campbell, *Quantifying magic for multi-qubit operations*, Proc. R. Soc. A **475**, 20190251 (2019), `arXiv:1901.03322`.
