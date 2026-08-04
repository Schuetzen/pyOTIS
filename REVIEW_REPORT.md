# PyOTIS 稿件审阅与修订报告

日期：2026-07-24

本报告分两部分。第一部分是你指出的四个问题的处理结果；第二部分是在核对数据过程中发现的、比格式问题更要命的数据完整性与可复现性问题，以及已经做完的修复。

---

## 第一部分：你提出的四个问题

### 1. Application 命名跳号（App 1–4 → 6 → 5 → 7）

**原因**：正文沿用了 OTIS 发行版的算例编号，但图里按面板顺序排（1,2,3,4,6），5 被挪到标定小节，7 又单独一节，于是读者看到的顺序是 1,2,3,4,6,5,7。

**处理**：全文不再用编号称呼算例，改用「地点 + 溶质」的描述性名字：

| 现在的叫法 | 原来的叫法 |
|---|---|
| Uvas Creek, chloride | App. 1 |
| Uvas Creek, strontium | App. 2 |
| Single reach, first-order decay | App. 3 |
| Huey Creek, lithium | App. 4 |
| Clackamas River, rhodamine WT | App. 5 / Application 5 |
| St. Kevin Gulch, dissolved iron | App. 6 |
| Green Creek | App. 7 / Application 7 |
| Kielstau River | E-OTIS benchmark |

发行版编号只在 Table 3（唯一一张算例总表）的最后一列出现一次。正文、图注、图内标签里 `App.` 已经一个都不剩（可用 `grep -n "App\." paper/manuscript.tex` 验证，输出为空）。

### 2. 图表混乱、表格里的 Panel / Figure 索引列

**处理**：三张带索引列的表全部处理掉了。

- `tab:manual_cases`（有 `Panel` 列）→ 删除，内容并入 Table 3，无索引列
- `tab:eotis_cases`（有 `Figure` 列）→ 删除，信息本来就重复
- `tab:qual2e_species`（有 `Panel` 列）→ 移到附录，删掉 `Panel` 列

「(a)(b)(c)」现在只出现在图内面板标签和图注的叙述里，不再作为表格的一列。

### 3. Results 结构

按你要求重排为四段，每段都有量化结果：

```
4   Results
    Table 3  算例总表（唯一一处出现发行版编号）
4.1 Agreement with OTIS
    4.1.1 与 Fortran 前向解的逐点对比（量化）
    4.1.2 与实测数据的对比（量化：NSE / 峰值误差 / 偏差）
          — 含 Green Creek 多溶质
4.2 Agreement with OTIS-P     （标定，量化：逐参数百分差 + RSS + 置信区间）
4.3 Agreement with Enhanced OTIS（反应模块，量化：相对差 7.7e-15）
4.4 Numerical behaviour and computational cost
    收敛阶 / 计算耗时 / 求解器互换 / 参数敏感性
```

原来的 "Verification and validation strategy" 抽象讨论压缩成 Results 开头一段；"Browser-based demonstration interface" 是软件功能不是结果，移到第 3 章软件部分。

### 4. 图件统一重画

新建 `paper/figure_scripts/style.py`，所有图共用一套配色（Okabe–Ito 色盲安全配色）、字号、线宽、网格和图例规则。七张数据图全部重画：

| 文件 | 内容 |
|---|---|
| `fig_verification.pdf` | 6 面板：四条穿透曲线 + 铁的稳态剖面 + **与 Fortran 差异的量化面板** |
| `fig_field_agreement.pdf` | 2 面板：模拟-实测散点 + 逐断面 NSE（**替代原来 11 行的 GOF 表**）|
| `fig_calibration.pdf` | 3 面板：两个河段的标定曲线 + **参数比值与 95% 置信区间**（替代原标定表的一半）|
| `fig_eotis.pdf` | 3 面板：保守示踪剂 + 反应性磷 + **九个物种与 MATLAB 的差异** |
| `fig_green_creek.pdf` | 3 面板：氯 / 硝酸盐 / 磷酸盐，含吸收与不含吸收两条线 |
| `fig_numerics.pdf` | 4 面板：网格收敛 / 运行时间 / 两种求解器 / 敏感性指数（**替代 Sobol 表和求解器对比表**）|
| `fig_species.pdf` | 附录：九物种时间序列，PyOTIS 对 MATLAB |

关于你说的两条硬要求：

- **「(a) 后面没有任何缩写词」**：`style.py` 的 `panel()` 函数是唯一的面板标签入口，标题一律写全称。现在是 `(a) Uvas Creek, chloride`、`(c) Two transport solvers on one input deck`、`(d) What controls the downstream peak` 这种，没有 `App 1`、`CN`、`BTC`、`DO`、`CBOD` 之类。坐标轴标签同样写全：`Chloride (milligrams per litre)` 而不是 `Cl⁻ (mg L⁻¹)`。
- **「legend 严格对应每一张图片」**：每个面板的 legend 只列这个面板里真正画了的东西。例如一阶衰减那个面板没有实测数据，legend 里就没有 "measured" 这一项（原来的脚本是所有面板套同一个 legend 模板）。

表格从 8 张减到 3 张：算例总表、求解器属性表、组件配置表，加附录里的九物种定义表。

---

## 第二部分：数据完整性问题（这部分比上面四条严重）

我把原始 USGS OTIS 的 Fortran 源码用 gfortran 编译出来（`otis.exe`、`otis-p.exe`），又把 MATLAB E-OTIS 用 GNU Octave 跑起来，然后逐一核对。发现三个问题。

### 问题 A：examples 里的「Fortran 参考解」其实是 PyOTIS 自己的输出

`examples/app1/echo.out` 第一行：

```
Version: Python 1.0 (converted from MOD40)
```

所有 `examples/*/​*.out` 都和发行版原文件不一致，是被 PyOTIS 运行时覆盖的。`make_fig_apps_verification.py` 读这些文件画「Fortran OTIS」虚线，所以原来那张验证图是 PyOTIS 跟自己比。`tests/baseline/*.npz` 的文档字符串也写明是 "captured from the verified code"，因此论文里 10⁻¹⁰ 容差描述的是跟自己历史快照的一致性，不是跟 Fortran 的一致性。

**修复**：`examples/reference/` 目录存放发行版原始 `.out` 文件，作为只读参考；新的验证脚本只读这个目录，绝不读会被覆盖的工作目录。

### 问题 B：`examples/app5/data.inp` 被覆盖，实测数据丢失

根因很具体：`pyotis/config.py` 的 `read_control_file()` 把控制文件第 3 行起的所有行当作**溶质输出文件名**。但 OTIS-P 的控制文件第 3 行是 `data.inp`——观测数据文件：

```
params.inp     ← 1 参数文件
q.inp          ← 2 流量文件
data.inp       ← 3 观测数据（OTIS-P），被当成输出文件覆盖
star.inp       ← 4 STARPAC 输入
params.out     ← 5
star.out       ← 6
solute.out     ← 7 真正的溶质输出
```

而 `otisp.py` 的 `run_otisp()` 最后一步调用 `run_otis(control_file, output_dir)`，于是每跑一次标定就把观测数据覆盖一次。`app5/`、`app5/run2/`、`app5/run3/` 三份 `data.inp` 全部被覆盖成模拟输出。我在容器里复现了这个过程。

顺带一个相关的 bug：`run_otisp()` 结尾那次 "final forward simulation with estimated parameters" 调用 `run_otis(control_file, ...)`，而 `run_otis` 会**从磁盘重新读一遍 params.inp**，所以返回的曲线用的是标定前的参数，不是标定后的。我用两组差异很大的参数验证过，返回的 RSS 完全一样。

**建议修复**（我没有改 `src/`，避免和你正在做的改动冲突）：

1. `read_control_file()` 增加一个 `mode='otis'|'otisp'` 参数，OTIS-P 模式下按 7 行布局解析，输出文件只取第 7 行；
2. `run_otisp()` 最后不要重跑 `run_otis(control_file)`，而是用内存里已标定的 `grid`/`chem` 直接前向积分；
3. 打开输出文件前检查是否会覆盖控制文件里声明的输入文件，若会则直接报错。

**已恢复**：`examples/app5/data.inp`、`run2/data.inp`、`run3/data.inp` 三份都换回发行版原始观测数据。

### 问题 C：`examples/app1/q.inp` 与发行版不一致（这个改动是对的）

reach 1 的 `QLATIN` 从发行版的 `1.00` 改成了 `0.00`。我验证过：

- 用改过的卡跑重新编译的 Fortran → 输出与发行版 `cl.out` **逐字节相同**（max diff = 0.0）
- 用发行版原卡跑 → 差 67%

所以是上游镜像的 `q.inp` 有笔误，你的改动是修正。但论文里 "reads the original input decks without modification" 这句需要说明，我已经在 4.1.1 加了一段。

---

## 第三部分：重做验证后的结果（已写进新 Results）

### 与 Fortran OTIS

参考解用发行版原始 `.out`，输入卡用本地（修正过的）卡。Fortran 输出是 7 位有效数字的 E 格式，所以能判别的极限就是末位的半个单位。

| 算例 | 断面数 | 最大绝对偏差 | 在末位半个单位内 |
|---|---|---|---|
| Uvas Creek, chloride | 5 | 5.0×10⁻⁶ | 100% |
| Uvas Creek, strontium | 5 | 5.0×10⁻⁷ | 100% |
| Single reach, decay | 2 | 5.0×10⁻⁶ | 100% |
| Huey Creek, lithium | 4 | 5.0×10⁻⁷ | 100% |
| Green Creek（5 次运行）| 20 | 5.0×10⁻⁶ | 100% |

合计 **36 个监测断面**全部通过。所有偏差恰好等于末位半个单位，说明差异纯粹是打印格式的舍入，不是算法差异。

论文里的说法改成：「在参考输出所能表达的全部精度内一致」，并明确指出 10⁻¹⁰ 那个数字描述的是包与自身基线的回归容差。这个说法审稿人挑不出毛病。

### 与实测数据

11 个断面，中位 NSE = 0.97，10 个超过 0.94。最差的是 Uvas Creek 锶 618 m 断面（NSE 0.68，偏差 +10.6%），原因是单一混合储留区拟合不了那条长拖尾——这是模型结构的已知局限，不是实现的问题。和你原稿的数字基本一致（原稿写 0.98，实测重算是 0.974）。

### 与 Fortran OTIS-P

用恢复后的观测数据重跑：

| 参数 | 上游河段偏差 | 下游河段偏差 | 95% 置信区间跨度 |
|---|---|---|---|
| 主槽面积 A | +0.08% | −0.06% | ×1.0 / ×1.1 |
| 储留区面积 A_s | +0.68% | −0.53% | ×1.1 / ×1.3 |
| 交换系数 α | −0.74% | −0.57% | ×1.3 / ×1.6 |
| 弥散系数 D | **−34.6%** | −6.7% | **×6.6 / ×7.4×10⁵** |

这个结果比原稿强得多：三个参数吻合到 1% 以内，唯一不吻合的 D 恰好是置信区间跨了 5 个数量级的那个——**参数差异和可辨识性是同一件事的两面**，equifinality 的论证从定性变成定量。

RSS：PyOTIS 1.348 / 0.345，Fortran OTIS-P 1.507 / 0.363，即 PyOTIS **低 10.5% 和 4.9%**（原稿写「高 5.2%」）。

⚠️ **一个必须写进论文的前提**：用 SciPy 默认的 trust-region 设置，第一个河段跑 2 次函数求值就以 `xtol` 满足退出，参数一步都没动（first-order optimality 2.97×10⁷）。四个参数跨 5 个数量级（α≈2×10⁻⁴ 到 A≈5×10¹），必须取对数再优化才能真正收敛。上面的结果是取对数后的。这一点我写进了 4.2 和结论——对用通用优化器做暂态储留标定的人来说，这是很实在的一条经验。

### 与 MATLAB E-OTIS

你给的 https://github.com/fpandara/E-OTIS 已经 clone 下来，`TSMandR_runmodel.m` 用 Octave 跑通了（转换脚本在 `paper/verification/eotis_ref.m`，参数由 `InputData.xlsx` 自动生成）。九个物种在 901 个输出时刻的对比：

| 物种 | 最大相对差 |
|---|---|
| 藻类生物量 | 9.0×10⁻¹⁶ |
| 溶解氧 | 7.7×10⁻¹⁵ |
| 碳质需氧量 | 0（逐位相同）|
| 有机氮 | 2.3×10⁻¹⁵ |
| 氨氮 | 6.9×10⁻¹⁶ |
| 亚硝酸盐氮 | 9.7×10⁻¹⁶ |
| 硝酸盐氮 | 1.3×10⁻¹⁵ |
| 有机磷 | 3.7×10⁻¹⁵ |
| 溶解磷 | 3.1×10⁻¹⁵ |

全部在双精度舍入水平。**这条参考现在是「跑了一遍已发表的代码」而不是「读了一张存下来的表」**，比原来强——`matlab_all_species.csv` 已随交付文件一起给你，`paper/verification/` 里有完整的复现脚本。

### 数值行为

- 收敛阶：Richardson 自收敛斜率 2.21（理论 2.0）。对 Ogata–Banks 解析解的误差在 dx≈5 m 以下变平，是上游边界条件「斜坡 vs 阶跃」的建模差异造成的下限，不是离散化的问题——这一点在论文里说清楚了。
- 计算开销：同机同条件下 PyOTIS 比重新编译的 Fortran 慢 **85–260 倍**（随问题规模增大）。原稿的性能表是在你 Windows 工作站上测的，两侧口径不完全一致；新的数字两侧都在同一台 Linux 主机上单线程测。
- 敏感性：640 次模型求值，α 的总阶指数 0.89，D 0.075，A_s 0.047。原来的 `scripts/run_sobol.py` 因为 `_modify_params()` 里 `lines[30]` 硬编码行号加上 `except: return np.nan` 吞异常，输出全是 NaN；新脚本 `paper/verification/run_sobol.py` 按内容定位河段行，并且断言输出有限。

---

## 交付内容

```
paper/manuscript.tex          重写后的稿件（42 页，编译无 undefined reference）
paper/manuscript.pdf          编译结果
paper/figures/fig_*.pdf       7 张重画的图
paper/figure_scripts/style.py 统一样式模块
paper/figure_scripts/fig_*.py 7 个绘图脚本
paper/verification/           全部验证脚本（Fortran 对比、标定、GOF、Sobol、Octave 转换）
paper/verification/matlab_all_species.csv   MATLAB 九物种参考输出
examples/reference/           发行版原始 .out 参考解（只读，勿覆盖）
examples/app5/data.inp        恢复的实测数据
examples/app5/run2/data.inp   同上
examples/app5/run3/data.inp   同上
```

原来的 `paper/figures/` 里 `fig_apps_verification.pdf`、`fig08_calibration_fit.pdf`、`fig09_benchmark.pdf`、`fig10_eotis_validation.pdf`、`fig_eotis_allspecies.pdf`、`fig05_convergence.pdf`、`fig_solver_comparison.pdf`、`fig_app7_green_creek.pdf` 已经不再被引用，确认新图没问题后可以删掉。`fig01_otis_schematic.pdf`、`fig02_storage_mechanisms.pdf`、`fig_framework.pdf`、`Screenshot.png` 四个示意图保留原样。

---

## 还需要你决定的三件事

1. **`src/` 的三个 bug 我没有动**（控制文件解析、`run_otisp` 重读磁盘、输出覆盖输入的保护）。这三个是真 bug，但改动会碰你正在维护的代码，等你确认后我再改，或者你自己改。

2. **性能表的机器口径**。新数字是云端 Linux 单线程测的。如果你希望论文里保留你 Windows 工作站的数字，需要在同一台机器上把 Fortran 也编译一次重测，否则两侧不可比。

3. **`tests/baseline/` 的定位**。现在的 npz 是 PyOTIS 自身快照，作为防回归测试是合理的，但不能当作对 Fortran 的验证。建议再加一组以 `examples/reference/` 为基准的验收测试，我可以写。
