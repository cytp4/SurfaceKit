# SurfaceKit 06 Surface Symmetry / Wallpaper Group 与 STMpat 对照分析

## 审查范围

本分析基于以下内容进行只读检查：

- SurfaceKit 的 `HANDOFF.md`；
- SurfaceKit 的 06 交互菜单、CLI 和 symmetry 工作流；
- SurfaceKit 当前调用的 Legacy wallpaper group / adsorption 脚本；
- `D:\codex\STMpat` 中的 wallpaper group、asymmetric surface unit、图像验证代码、测试和交接文档。

本轮只进行分析，没有修改程序代码。

## 总体结论

06 模块并不是“没有代码”，而是处于以下状态：

- 后端 API 和 CLI 已具备不少功能。
- 交互菜单中的 01–07 目前全部被人为连接到“功能待开发，暂不可用”。
- 现有后端主要包装两份大型旧脚本，缺少针对当前 SurfaceKit 的系统测试。
- 当前所谓“detect wallpaper group candidates”主要依据二维晶格长度和夹角，只能判断“哪些群在度规上可能成立”，并没有真正验证 POSCAR 的原子排列是否满足该 wallpaper group。
- STMpat 的纯二维群论与 ASU 几何实现明显更成熟，适合移植到 SurfaceKit；但图像像素处理和 Qt 界面不适合直接搬入。

因此，下一步不建议简单启用现有菜单，而应先替换或校正底层二维群论，再加入真正的原子结构对称性验证。

## 一、SurfaceKit 06 当前已有的功能

主要封装位于 `surface_workflow/workflows/symmetry.py`。

| 功能 | 当前代码能力 | 当前可用程度 |
|---|---|---|
| 输入结构 | 可读取 slab POSCAR；也可从 bulk 临时切 slab | 后端已有 |
| 表面超胞 | 支持 diagonal、named surface cell、一般二维矩阵 | 后端已有 |
| 二维晶格分类 | 根据 `a`、`b`、`gamma` 识别 oblique、rectangular、square-like、hexagonal-like | 可运行 |
| Wallpaper 候选 | 按二维晶格类别列出度规允许的群 | 可运行，但不是原子结构鉴定 |
| 17 个 wallpaper group | 包含 p1 到 p6mm 的操作、一般位置重数和 ASU 模板 | Legacy 脚本实现 |
| ASU | 为指定 parent group 构造 asymmetric unit | 后端已有 |
| Subgroup bundle | 生成 parent group 及兼容 subgroup 的 ASU 集合 | 后端已有 |
| 图形与审计 | 可输出 group JSON、CSV 和 ASU PNG | 后端已有 |
| ASU 撒点 | 可在 ASU 内按固定 Cartesian 间距产生候选点 | 后端已有 |
| Wyckoff-like 撒点 | 支持特殊点，以及 mirror/glide line 离散采样 | 后端已有 |
| 对称轨道 | 将 ASU 中一个 seed 扩展为完整 wallpaper-group orbit | 后端已有 |
| 吸附枚举 | 支持轨道占据、1–5 种元素、固定占据数/范围、距离过滤 | 后端已有 |
| 结构输出 | 可写 POSCAR、CIF、XYZ、JSON/CSV | 后端已有 |
| 汇总 | 统计 JSON、POSCAR、PNG 文件 | 功能较简单 |
| 交互菜单 | 01–07 全部显示暂不可用 | 当前不可用 |
| CLI | analyze、asymmetric-unit、subgroups、seeds、generate-adsorption、summarize | 已注册 |

CLI 已注册相关子命令，而交互菜单虽然已经写有内部处理函数，最终仍全部连接到 `symmetry_unavailable`。

## 二、当前实现中最需要注意的问题

### 1. “候选 wallpaper group”不是实际原子对称性

当前 `get_surface_2d_info()` 只分析晶胞面内度规。例如一个六角晶胞，即使表面原子、缺陷或吸附物已经破坏六重对称性，仍然可能列出：

- p3；
- p3m1；
- p31m；
- p6；
- p6mm。

`recommended_parent_group` 实际上偏向选择“数学 ASU 可以构造的最高候选群”，而不是原子 motif 最符合的群。

所以目前输出应理解为：

```text
lattice-compatible wallpaper groups
```

不能称为：

```text
detected atomic wallpaper group
```

这是启用 06 菜单前最需要解决的问题。

### 2. 后端依赖大型 Legacy 脚本

当前工作流会动态加载：

- `surface_symmetry_workflow_special4_fixed_v4.py`；
- `surface_symmetry_adsorption_v15.py`。

这些脚本包含多轮覆盖式定义和历史修补，维护难度较高，也不适合继续作为长期核心。

### 3. p3m1 / p31m 存在标签风险

SurfaceKit Legacy 引擎中的两个分支仍采用：

- `p3m1 -> m0`；
- `p31m -> m30`。

STMpat 后续复核后采用了相反的、经过测试的定义：

- `p3m1 -> m30`；
- `p31m -> m0`。

这会影响：

- 群名判断；
- 镜线方向；
- ASU 选择；
- subgroup/吸附轨道标签；
- p3m1 与 p31m 的物理解释。

因此，在没有完成权威操作表测试前，不宜直接开放 SurfaceKit 的高对称六角群菜单。

### 4. 当前 ASU 验证主要验证数学平铺

Legacy 引擎会检查：

- ASU 面积是否为 `1/m`；
- 对称操作是否保持二维 metric；
- 随机点通过操作是否能由 ASU 唯一覆盖。

这能验证“多边形和群操作是否自洽”，但没有验证：

- 原子元素是否正确映射；
- 原子高度是否映射；
- 不同表面层是否映射；
- Selective Dynamics 是否闭合；
- 表面缺陷和吸附物是否破坏该群。

### 5. 缺少 SurfaceKit 自己的直接回归测试

现有测试中几乎没有针对 06 工作流 API、17 群操作、ASU 平铺和原子映射的独立测试。即使 Legacy 脚本在若干案例中可运行，也不足以直接启用菜单。

## 三、STMpat 已经具备的能力

STMpat 的工作对象是 STM 图像，而不是 POSCAR。其主要能力包括以下几类。

### 1. 完整的 17 个 wallpaper group 操作

`stm_surface_analyzer/core/symmetry/asu.py` 提供：

- 仿射矩阵 `M`；
- fractional translation `t`；
- 60°/120° 六角基矢转换；
- centered rectangular primitive setting；
- p4m/p4mm、p4g/p4gm、p6m/p6mm 名称兼容。

### 2. 从操作自动推导对称元素

STMpat 可以从仿射操作推导：

- 旋转中心及旋转级数；
- mirror lines；
- glide lines。

这比 SurfaceKit Legacy 中手工硬编码镜线、滑移线更可靠。

### 3. 度规感知的动态 ASU

`stm_surface_analyzer/core/symmetry/validation.py` 使用实际二维晶格 metric 构造 Dirichlet 型 ASU，而不是完全依赖静态多边形模板。

还支持：

- 等价 ASU 变体；
- 跨周期边界的 ASU fragments；
- 标准/紧凑 ASU 方案；
- ASU 完整平铺验证。

### 4. STM 图像重建和群评分

STMpat 可以：

- 从 STM 图像截取晶格单胞；
- 只用 ASU 内像素重建完整单胞；
- 搜索等价基矢方向；
- 优化 wallpaper-group origin；
- 计算实空间残差；
- 计算 Fourier amplitude/phase 残差；
- 使用 NRMSE、SSIM、coverage 评价重建；
- 对允许的 wallpaper groups 给出排序。

### 5. 测试体系更完善

STMpat 已有针对以下内容的测试：

- 17 群操作闭包；
- 一般位置重数；
- metric 保持；
- p3m1/p31m 镜线与三重中心关系；
- ASU 面积；
- 动态 ASU 覆盖率；
- 等价 ASU；
- 逐步重建和完整重建一致性；
- 60°/120° 六角基矢。

## 四、哪些 STMpat 代码适合放入 SurfaceKit

### 适合移植的部分

以下代码适合移植，但应复制并重构为 SurfaceKit 自有模块：

- 17 群权威仿射操作表；
- 名称规范化；
- 60°/120° 基矢转换；
- 晶格类别与 wallpaper group 度规约束；
- 动态 metric-aware ASU；
- 等价 ASU 和周期 fragments；
- 对称元素自动推导；
- 群闭包、重数、metric、ASU 平铺测试；
- origin/basis 等价变换搜索的数学部分。

### 不适合直接搬入的部分

- STM 图像像素提取；
- 灰度图对称平均；
- Fourier image residual；
- SSIM/NRMSE 图像评分；
- RGBA 逐步重建；
- Qt overlay/UI；
- `.stmproj` 工程模型。

建议不要让 SurfaceKit 运行时依赖 `D:\codex\STMpat`。更稳妥的是把经过验证的纯二维数学核心移植到：

```text
surface_workflow/symmetry2d/
  groups.py
  operations.py
  metric.py
  asymmetric_unit.py
  atomic_validation.py
```

这样 Linux 发布包可以独立运行，也不会把两个软件耦合起来。

## 五、推荐的下一步完善方向

### 第一阶段：先建立可信的二维群论核心

这是启用菜单前的必要工作：

- 用 STMpat 已验证的操作表替换 Legacy 操作表；
- 修正 p3m1/p31m；
- 统一 p4m/p4mm、p4g/p4gm、p6m/p6mm 命名；
- 从仿射操作自动推导旋转中心、镜线和滑移线；
- 动态生成 metric-aware ASU；
- 为所有 17 群建立闭包、重数、metric、平铺测试；
- 增加 `symmetry_operations_version`，避免以后修正操作表时无法识别旧结果。

### 第二阶段：实现真正的 POSCAR 原子 wallpaper group 鉴定

建议允许用户选择分析范围：

- 仅 top layer；
- top 2–3 layers；
- 全 slab；
- 指定元素；
- 指定原子层。

对每个候选操作验证：

- 元素必须相同；
- 面内坐标在二维 PBC 下匹配；
- 相对表面高度匹配；
- layer provenance 匹配；
- Selective Dynamics 可选匹配；
- 输出最大、RMS 映射残差和未匹配原子数。

最终报告要明确区分：

```text
Lattice-compatible groups
Atomic-motif-confirmed groups
Best confirmed group
Rejected groups and reasons
```

对于弛豫后轻微偏离对称性的结构，应提供 tolerance scan，而不是直接强制判成 p1。

### 第三阶段：重新定义 SurfaceKit 中 ASU 的用途

对于 POSCAR，ASU 不应被理解为“把 slab 切掉只剩一块”，因为那会破坏周期结构。

更合理的定义是：

- 标记独立表面原子；
- 给出每个原子的 symmetry orbit；
- 标记 Wyckoff-like special positions；
- 标记 ASU 内独立 adsorption sites；
- 从一个独立位点扩展完整等价轨道；
- 输出带编号的 XYZ/CIF/PNG/SVG。

也就是说，ASU 是“减少独立变量和吸附搜索空间”的工具，而不是一个可直接做 VASP 的截断 slab。

### 第四阶段：让 06 与 05 分工清晰

建议：

- 06 负责 symmetry detection、ASU、subgroup、site orbit；
- 05 负责实际添加吸附物、合理高度、距离筛选和完整 VASP 输入。

目前 06 的 Legacy 吸附生成器只使用固定高度和较简单的距离阈值，不应重复发展成另一套吸附框架。06 最好把 seed/orbit catalog 交给 05 已成熟的：

- radius scan；
- reference bond；
- manual bond/height；
- Selective Dynamics；
- POTCAR/KPOINTS；
- 完整工作目录输出。

### 第五阶段：再开放交互菜单

推荐未来菜单调整为：

```text
01  Analyze atomic surface symmetry
02  Inspect/select asymmetric surface unit
03  Explore subgroups and symmetry breaking
04  Generate independent adsorption-site orbits
05  Build adsorption structures from selected orbits
06  Compare with STM-derived wallpaper evidence
07  Summarize symmetry analyses
```

其中第 06 项可作为以后与 STMpat 联动的可选功能：

- 导入 STMpat 导出的 wallpaper group、基矢、origin 和可信度；
- 与 POSCAR 原子结构鉴定结果取交集；
- 报告实验 STM 与理论 slab 一致/不一致的对称操作；
- 不直接读取 STMpat 内部工程数据库，也不形成运行时依赖。

## 六、建议的实施优先级

建议按以下顺序推进：

1. 迁移并验证 STMpat 的纯二维群论核心。
2. 实现原子 motif 对称操作验证。
3. 动态 ASU 和原子/位点轨道可视化。
4. 将轨道结果交给 05 的成熟吸附生成器。
5. 最后启用 06 交互菜单。
6. STM 图像与 POSCAR 联合分析作为独立增强功能。

最重要的是前两步。如果只把当前 Legacy 菜单打开，界面看似完整，但可能把“六角晶格允许 p6mm”误报成“原子表面实际就是 p6mm”，这会实质性影响后续 ASU 和吸附结构，因此不建议这样做。

## 七、相关源码位置

### SurfaceKit

- `HANDOFF.md`
- `surface_workflow/workflows/symmetry.py`
- `surface_workflow/interface/menu.py`
- `surface_workflow/cli.py`
- `surface_symmetry_workflow_special4_fixed_v4.py`
- `surface_symmetry_adsorption_v15.py`

### STMpat

- `D:\codex\STMpat\HANDOFF.md`
- `D:\codex\STMpat\stm_surface_analyzer\core\symmetry\asu.py`
- `D:\codex\STMpat\stm_surface_analyzer\core\symmetry\constraints.py`
- `D:\codex\STMpat\stm_surface_analyzer\core\symmetry\validation.py`
- `D:\codex\STMpat\stm_surface_analyzer\core\symmetry\cip.py`
- `D:\codex\STMpat\stm_surface_analyzer\core\symmetry\overlay.py`
- `D:\codex\STMpat\tests\test_core_algorithms.py`
- `D:\codex\STMpat\docs\REVIEW_wallpaper_group_ops_20260810.md`
- `D:\codex\STMpat\docs\REVIEW_p3m1_p31m_verdict_20260811.md`

