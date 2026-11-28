# 五维 D5 堆积反例候选 — 研究笔记（中文）

英文概览见 [README.md](README.md)。本文件记录文件说明、数值检查结果、修订记录与查新结论。

## 文件
- `d5_jamming.tex`：英文论文源文件，自带参考文献；无外部图片或 BibTeX 依赖。**2026-11-28 审查后已重写**（见“修订记录”）。
- `d5_jamming.pdf`：由修订后的 `.tex` 用 pdfLaTeX（WSL，TeX Live 2022）实际编译得到，13 页。修订前的旧 PDF 只保留在本地的旧 zip 中，不纳入版本库。
- `D5Jamming.lean`：Lean 4 + mathlib 部分形式化代码，共 22 条引理（标量不等式与模 8 的有限证书，对应 L = 8 实例）。**已编译通过**（见“编译”一节）。它不包含从几何命题到这些引理的归约，所以验证的是代数部分而不是定理本身。
- `check_finite.py` 和 `finite_checks.txt`：精确整数有限检查（模 L 证书，L = 4, 6, 8, 10, 12）及实际输出。
- `check_jamming_lp.py`：一阶严格堵塞的线性规划检验（含应变、tr E ≤ 0）以及最小球心距、最大空洞的数值搜索。需要 numpy、scipy。
- `check_bar_nullity.py`：完整接触线杆系刚度矩阵的零空间维数（应为 5，仅平移）。需要 numpy、scipy。
- `index.html`、`assets/`、`data/`、`.nojekyll`：项目主页（仿 RIDGER 主页的结构与样式，纯静态、不加载外部资源）。
- `make_page_assets.py`：生成主页与 README 用到的全部图像和结构因子数据。球体图是五维堆积的三维截面 x₄ = ½、x₅ = 0（取两层）；结构因子点是对 L = 4、p = ½、胞长 16 的周期构型逐球心直接求和，400 个独立构型取均值。需要 numpy、pillow、matplotlib。

## 编译
TeX：`pdflatex d5_jamming.tex` 两次，或者 `latexmk -pdf d5_jamming.tex`。重写后的 `.tex` 已于 2026-11-28 实际编译通过：无错误、无未定义引用、无 overfull/underfull 警告。

Lean：先安装 Lean 4 / elan，并进入一个已配置 mathlib 的项目（参考 https://leanprover-community.github.io/get_started.html 的安装流程）。将 `D5Jamming.lean` 放在项目根目录，运行：

```sh
lake exe cache get
lake env lean D5Jamming.lean
```

项目的 Lean 版本须匹配其 mathlib 版本。2026-11-28 在 WSL（Ubuntu 22.04）中用 Lean 4.37.0-rc1 与 mathlib v4.37.0-rc1（修订 31ce06ea）实际编译：无错误、无 `sorry`，`#print axioms` 对全部 22 条定理只报告 `propext`、`Classical.choice`、`Quot.sound` 三条标准公理。首次编译时修正了两处（`center` 与 `inserted` 需标记 `noncomputable`），并把有限枚举的证明由 `native_decide` 换成了由内核归约的 `decide`。

## 数值检查（均非证明）
```sh
python check_finite.py
python check_jamming_lp.py 4 4 backbone     # 骨架，约 15 秒
python check_jamming_lp.py 4 4 fillB        # 全部空腔取 B 态
python check_jamming_lp.py 2 4 backbone     # 反向对照：L = 2 应判为不堵塞
python check_bar_nullity.py 4 4
python check_bar_nullity.py 4 8             # 约 1 分钟
python check_bar_nullity.py 8 8             # 约 4 分钟
```
已实际得到的结果：
- L = M = 4 的骨架与全 B 填充：LP 可行锥平凡；L = 2 对照被正确判为不堵塞。
- (L, M) = (4,4)、(4,8)、(8,8)：零空间维数均为 5。
- L = 4、8 的全 B 与随机混合填充：最小球心距恰为 √2，随机搜索到的最大空洞半径约 1.22–1.26 < √2。
- 没有完成的：M ≥ 6 的完整 LP（L = 6、8 的 LP 运行十多分钟未结束，已中止）。可设 `SKIPLP=1` 只跑距离与空洞检查。

## 论文中的结论（修订后）
1. 对任意偶数 L ≥ 4：八球/一球替换的精确非重叠性、对所有赋值的饱和性与填充锁定。
2. 公共骨架及所有周期填充相对于每个周期格严格堵塞（Connelly–Shen–Smith 的 consistently strictly jammed），含非线性运动排除。
3. 非周期配置：仿射无增体积边界加有限支撑修正下刚性；对无穷远趋零的修正一阶刚性（新增命题）。
4. 独立替换时 Var(N_R) = 49κ₅p(1−p)R⁵/L⁵ + O(R⁴)（由下界加强为精确渐近）；固定粒子数周期系综的小波矢结构因子极限 49p(1−p)/(L⁵/2 − 7p)，L = 4、p = 1/2 时约 0.0241。
5. 所有确定性结论对任意赋值成立；分层相关的标记场给出 Var(N_R) ≳ R⁹。
6. （第 6.4 节，新增）确定性的极限周期分层：η_a = v₂(a+ω) 的奇偶，即周期倍增序列。每个有界图案都沿一个满秩格周期性重复，周期近似体全部超均匀、饱和、严格堵塞，但极限满足 Var(N_R) ≥ κ₄²R⁸/(5L⁸)（有完整证明）。Fibonacci 分层数值上指数约为 6，未证明。

## 修订记录（2026-11-28）
- 空腔周期由固定的 L = 8 推广到任意偶数 L ≥ 4（L = 4 时非超均匀效应约为原来的 32 倍）。
- 方差结论由 liminf 下界改为精确渐近，新增随机平移球内格点数方差引理。
- 新增一般平稳遍历标记场的注记、趋零修正的一阶刚性命题、关于无穷远运动类的注记（有界“开裂”运动对任何堆积都存在）。
- 引言重写：直接引用 Torquato, Phys. Rev. E 103, 052126 (2021) 的 defect-free 修订猜想，把结果定位为“原猜想的饱和条件在 d = 5 不充分”的严格构造，不主张反驳修订猜想。
- 去掉 “Research draft” 页眉、标题脚注和结尾的审查状态表；作者栏填为 Yihao Chen, College of Engineering, Peking University。
- 参考文献表改为与 RIDGER 论文（*Seen but Not Connected*）一致的格式：按第一作者姓氏排序、作者全名、期刊全称、“卷(期):页码, 年”，DOI 以标题超链接保留。
- 新增参考文献：Torquato 2018 (Phys. Rep.)、Torquato 2021、Donev et al. 2004、Bezdek–Bezdek–Connelly 1998。

## 第 6.4 节的数值核对（2026-11-28）
`python check_layered_variance.py` 实际输出的要点（L = 4）：
- 证明链逐项成立（R = 20、40、80、160）：2^J ≤ 5R/L；|s_a| ≤ R/2 的层上 W_a/(κ₄R⁴/L⁴) 最小值约 3.98–4.53（证明用的下界是 3）；实测方差 ≥ (2/9)·2^(−J)·ΣW_a² ≥ κ₄²R⁸/(5L⁸)。实测方差约为第一个下界的 2.5 倍、最终下界的 35 倍。
- 方差的局部指数：周期倍增 8.00（精确计数 R ≤ 160，光滑模型到 R ≈ 8×10⁴）；Fibonacci 5.8–6.2；随机分层 9.00；周期对照约 3.3–3.8（超均匀）。
- 与 Oğuz–Socolar–Steinhardt–Torquato 2019 的一维指数 α（周期倍增 1、Fibonacci 3）按 Var ≈ R^(9−α) 对应；这个对应关系是本文的启发式，不在该文中，也没有证明。

## 查新结论（2026-11-28）
约 30 次检索（arXiv、期刊、引用 arXiv:2103.14989 的 45 篇文献标题、MathOverflow、2025–26 年 AI 辅助数学预印本）**没有发现**已发表的“饱和 + 严格（或集体）堵塞 + 非超均匀”的等径球显式构造，也没有发现“把晶格中一簇球换成更少的球而保持堵塞/饱和”的工作。把握度对 arXiv 与期刊约八成半，对学位论文、报告、博客较低。未能核对的包括：Stillinger–Sakai–Torquato 2003 与 Bezdek–Bezdek–Connelly 1998 的全文、引用 2003 年原文的全部文献。

据此新增的引用与注记：
- 引言：空位缺陷例子（Stillinger–Sakai–Torquato 2003；Torquato 2018 Phys. Rep. 第 11.1.3 节）、缺陷对超均匀性的影响（Kim–Torquato 2018）、d = 3–5 的 MRJ 数值结果（Maher–Jiao–Torquato 2023）。
- 定义部分：周期严格堵塞与晶胞选取的依赖性（Donev et al., J. Appl. Phys. 2004）。
- 第 2 节新增“层图像”注记（Conway–Sloane 1995；Cohn–Rajagopal 2024）。
- 第 6 节新增注记：按 Lachièze-Rey（arXiv:2510.18392，定义 6.2）以“依分布连续”表述的试探性定义，本文的随机堆积**不是**严格堵塞的（连续降低 p 即可提高强度）；该定义下只有强度最大的过程才严格堵塞，与本文的力学定义不同。此处对定义 6.2 的转述来自 PDF 文本抽取，**需对照原文核对**。
- 注明 D_d (d ≥ 3) 的 uniform stability 已知（Bezdek–Bezdek–Connelly 1998，仅据摘要）。

## 还未完成
- 人工通读新 PDF 的排版与内容。
- 把 Lean 形式化扩展到几何归约、骨架刚性和概率部分（目前只覆盖标量与有限引理）。
- 无限支撑、非周期集体运动的非线性刚性，以及 Bezdek–Bezdek–Connelly 意义下的 uniform stability。
- 二维、三维的类似构造。
- 尚无独立同行审查；新颖性见查新结论。
