# Surface 04 → 05：三条空通道的应变滑移（v0.1.56）

原 06 改为 05，菜单名称为 `Strain-distributed registry slip with three empty channels`。
仅入口编号和名称改变；本页的生成算法、参数、CLI `surface triangle-contraction-slip`
及输出目录 `generated/surface_triangle_contraction` 均不变。

## 新推荐模式

菜单默认使用 `flexible_triangle_channels`。输入 n 表示**完整滑移三角内核**的
边原子数，不包含外围装饰；两区内核保持共同缩放的规则整数晶格。
未滑移侧可沿三条边增加一条有限长度的外排，枚举长度和偏移；三个对应顶点
附近可从预定义两层近邻晶格中选取相连小簇。三边与三个角的选择由完整 C3
轨道生成，不各自任意添加，也不移动深层或改变晶胞。

允许短排不延伸到三角顶点。实际相向的连续区间必须至少有两对原子，保持
`0.9–1.1 g0` 空带宽度、`0.05 dNN` 最大切向错位及零带内占据。
三个对称区间严格对应。图中完整内核与外围点分开显示；报告保存实际占位的
基本三角网格单元，不用凸包把缺失外围点视为已经填满。

高级设置：

| 参数 | 默认值 | 含义 |
| --- | --- | --- |
| `--edge-row-lengths` | `auto` | 第一外排全部合法连续段；也可 `0`、`3`、`3,6,9` |
| `--max-corner-atoms` | `9` | 两区顶点小簇总原子预算，3 的倍数 |
| `--max-net-added-atoms` | `9` | 相对输入表层允许的净增加上限，3 的倍数 |
| `--max-decoration-trials` | `2000` | 有界组合试算数 |
| `--max-output-structures` | `50` | 合格候选排序后的输出上限 |

优先复用原有表层原子；输出分别记录实际复用、删除和新增，不把外围格点数
误当作净增加数。候选按顶层总数降序、配对误差升序、编辑量升序和稳定坐标
排序。周期等价表示及原子排列顺序去重，不合并不同横向排布。

先检查裸内核与短排，再检查顶点和组合。碰撞及短排空带预筛缓存复用；
空带已可行的短排优先作为组合种子。纯顶点后备最多消耗总预算三分之一，
给组合方案保留机会。预算耗尽时明确标记未搜完，剩余组合数未知而不是零。
默认不是无上限穷举；需要更多结果时可增加预算，保持几何门槛不变。

```bash
surfacekit surface triangle-contraction-slip \
  --poscar POSCAR --center-atom 111 --edge-atom-count 8 \
  --construction-mode flexible_triangle_channels --preview-only

surfacekit surface triangle-contraction-slip \
  --poscar POSCAR --center-atom 111 --edge-atom-count 9 \
  --construction-mode flexible_triangle_channels \
  --max-net-added-atoms 9 --max-corner-atoms 9 --no-potcar
```

Python/CLI 的旧默认值仍为 `paired_triangle_channels`，以避免改变既有脚本；
只有菜单推荐默认改变。新增参数传给原有两个公共入口即可。

**n=10 的计数限制**：该内核有55个原子，而完整外内核的三角数模3只能为0或1。
本例原表层111个原子模3为0；外围只增删三原子轨道不能改变余数，因此该
组合模式无法得到 n=10 的候选。程序在搜索前解释这个限制。这不意味着
其他几何模型在物理上不可能；需要允许 C3 固定单点编辑或改变完整内核规则，
本版不会擅自放宽这些已确认的条件。

输出包含 JSON/CSV、POSCAR/CIF/XYZ、配对表、空带及外围占位俯视图。
只有 accepted 才生成受约束 VASP 输入；诊断结构不生成运行包，不提交作业。
ZIP 不附带用户源结构或验证运行数据；实测记录见 `HANDOFF.md`。

## 保留的完整双三角形模式（v0.1.54）

显式选择 `paired_triangle_channels`。两个**实心、反向**正三角形共同按
`1−ε` 缩放：内部格点、行列顺序及直边精确保留，不再逐原子优化外围。
第二个三角形不是外包框架；它位于其余周期区域，允许跨胞展开。

## 新模式操作

1. 菜单 `04 → 06` 选择 POSCAR、中心、up/down、内三角形边长 n。
2. 默认扫描 2%、4%、6%、8%、10%、12%、15%、18%、20%、25%、30%；
   也可指定单值或范围。收缩量现在同时适用于两个三角形，晶胞不收缩。
3. 默认搜索最大外三角形，两种短程目标 registry；高级选项可固定外三角形 n。
4. 默认接受法向空带宽度 **0.9g₀–1.1g₀**，`g₀=2dNN/√3`。
   宽度指相对边缘原子行的垂直距离，而非原子球表面距离。
5. 预览后可复用搜索结果写盘，不会再次搜索。无解时可保存完整失败报告。

```bash
surfacekit surface triangle-contraction-slip \
  --poscar POSCAR --center-atom 111 --edge-atom-count 8 \
  --orientation up --compression 0.02 --preview-only

surfacekit surface triangle-contraction-slip \
  --poscar POSCAR --center-atom 111 --edge-atom-count 8 \
  --orientation up --compression 0.02 --outer-edge-atom-count max \
  --channel-width-min-ratio 0.9 --channel-width-max-ratio 1.1 --no-potcar
```

Python 入口仍为 `surface_c3_triangle_contraction_candidates` 与
`generate_surface_c3_triangle_contraction`；新默认参数为
`construction_mode="paired_triangle_channels"`、`outer_edge_atom_count="max"`、
`channel_width_ratio_bounds=(0.9,1.1)`。其他两个历史模式可显式选择；
`boundary_width_rows`、角点近似 C3、9 原子编辑上限等只用于历史模式，
不控制新模式。当前新模式要求原始顶层为完整的单元素密排周期晶格。

## 硬审计与输出

- 两个三角形内部和边缘全部保护，格点残差 `<1e-6 Å`；完整结构的
  元素、占据及属性必须满足严格周期 C3，不允许近似 C3 后备。
- 从无添加原子的数量上限开始逐级搜索外三角形；结果保留最大尺寸证明、
  更大尺寸失败记录和实际尝试/跳过计数。有限搜索无解会如实报告。
- 仅删除空带/交汇区的完整源 C3 轨道；不添加原子，不沿整个周期表面删整行。
  不再施加旧的最多删9个角点限制，也不拆分轨道来凑原子数。
- 三条空带完整覆盖对应边、同宽且无顶层占据。几何多边形分割审计周期胞：
  除两片完整三角形、三条空带及预定义顶角交汇区外，不允许多余缺口。
  每个交汇区凸片必须完全落入以一个三角顶点为中心、最大允许带宽为半径的圆内。
- 顶层最短三维周期距离仍须 `≥0.75dNN`；超过25%收缩不截断，明确拒绝。
  顶层—第二层短接触门槛保留。第二层以下、晶格、源元素和属性不变。
  **有意留空的带**不再套用跨带连接 `≤1.30dNN` 或全表面无空洞门槛。
- 对边有序一一配对，报告切向错位、法向波动及矩形余弦误差；不扭曲规则行列
  来制造“严格矩形”。外三角形尺寸优先，其次按配对误差排序。

每个合格候选包含 POSCAR/CIF/XYZ、`surface_triangle_contraction_info.json`、
`displacement_and_regions.csv`、`channel_geometry.json`、`edge_pairs.csv`，
以及 `top_view.png` / `periodic_top_view.png`（同时提供 SVG）。JSON 保存整数格点、
源—目标映射、周期展开、带多边形、删除轨道和全部门槛。合格结构有受约束 VASP
输入；失败结构只有诊断文件，前置筛选即失败时只写报告，没有 INCAR/KPOINTS。
不生成 `vasp.lsf`、不自动提交。示例不含授权 POTCAR，运行 VASP 前需自行配置。

## 实际交付示例

`examples/surface06_v0.1.54/` 包含与用户输入 SHA256 一致的333原子源文件、
合格 POSCAR、down朝向结构、周期俯视/对照图、逐边配对和 `verification.json`。

| 项目 | 实测 |
| --- | --- |
| 内 / 外三角形 | n=8 / n=11；36 / 66 原子 |
| 共同收缩 | 2%（间距为原来的0.98） |
| 空带参考及范围 | g₀=3.393932 Å；3.054539–3.733325 Å |
| 三条空带 | 均3.682416 Å（1.085g₀），占据均为0 |
| 顶层变化 | 111→102；删除3个完整三原子轨道；总原子数324 |
| 最短顶层接触 | 2.880447 Å |
| 切向配对偏差 | 0.029392 Å，不是严格矩形 |

n=12 外三角形需要78原子，与内36合计114>111，所以不添加原子时 n=11 达到
理论尺寸上限。此例没有额外缺口；图中红色是有意留空的边界，不是优化失控的空洞。
所有输出仅为弛豫初始结构，不是稳定相、基态或23-on-22重构。

在解压后的源码包内复现（下列两个 `/tmp` 输出目录须尚不存在）：

```bash
python scripts/validate_surface06_channels_release.py \
  --source docs/examples/surface06_v0.1.54/source_POSCAR \
  --output /tmp/surface06-v54-check --example /tmp/surface06-v54-example
```

以下保留历史模式说明；其阈值和收缩定义不适用于新默认模式。

## 历史：完整三角形与连续表面边界（v0.1.53）

v0.1.53 采用 `boundary_redistributed`。在短程滑移后的目标格点上构造完整
`n(n+1)/2` 原子的正三角形，通过完整 C3 轨道匹配输入原子，再优化外围原子的
二维位置。第二层及以下、晶格和原有原子属性保持不变。

## 操作方式

菜单选择 `04 → 06`，选择 slab POSCAR、顶层中心、up/down 和 n。
输入 n=8 表示每边8个格点、内三角形36个原子。

- 收缩比例0–30%现在指**内三角形**的间距缩短量。外围不再强制同一比例，
  而是通过连续位移补偿固定晶胞的面积，避免留下大片空洞。
- 默认扫描2%、4%、6%、8%、10%、12%、15%、18%、20%、25%、30%。
  超过25%的完整内三角形必然违反0.75 dNN短接触门槛，明确保留失败诊断，
  不截断或悄悄修改用户输入。
- `boundary_width_rows=auto`依次尝试1、2、3排；一个配置成功后跳过多余宽度。
  其余顶层也可作连续补偿位移。外围拟合三条边界带，角落允许两排宽的形状放松，
  不再要求存在完整n=11外包格点三角形。
- 两个分支代表正、反短程滑移的目标格点，不是旧模式17.88 Å的平移。
  这是目标占据构造，不表示同一批原子都执行同一刚性平移。
- 严格 C3 优先；仅全部守恒搜索失败后搜索角点组成，默认总增删数不超过9、
  组成试验不超过128。增删限定于完整三原子角点轨道，内三角形和边主体受到保护。
- 严格搜索仍失败时，默认允许角落有界近似 C3；最大旋转映射残差不超过
  `0.10 dNN`，角落之外仍须小于`1e-6 Å`。预览明确区分严格和近似结果。
  高级选项可选择`strict`，完全禁止这一后备。

```bash
surfacekit surface triangle-contraction-slip \
  --poscar POSCAR --center-atom 111 --edge-atom-count 8 \
  --orientation up --compression 0.02 --translation-branch 1 --preview-only \
  --construction-mode boundary_redistributed

surfacekit surface triangle-contraction-slip \
  --poscar POSCAR --center-atom 111 --edge-atom-count 8 \
  --boundary-width-rows auto --symmetry-policy strict_then_corner_relaxed \
  --max-vertex-edit-atoms 9 --max-composition-trials 128 --no-potcar \
  --construction-mode boundary_redistributed
```

不提供收缩参数时使用默认扫描。`--compression`与扫描上下界不能同时提供。
`--no-potcar`只适用于暂不组装本地赝势；运行VASP前需自行提供正确的授权POTCAR。
`--construction-mode legacy_rigid`保留旧整体收缩和周期刚性平移构造，作为诊断对照。

## 验收与输出

所有候选均独立审计整个周期表面，即使发现短接触也继续报告空洞。
硬门槛：顶层最短距离≥0.75 dNN、周期三角网最长边及区域连接≤1.30 dNN、
最大空洞半径≤0.85 dNN、顶层边界配位≥4，并检查顶层—第二层三维短接触。
内三角形不得变形或退回未滑移目标；外围三边直线性作为形状目标和报告指标。

输出位于`generated/surface_triangle_contraction`，包含JSON/CSV汇总，
每个候选的POSCAR/CIF/XYZ、逐原子位移与区域、源—输出映射、优化状态、
角点增删来源和所有失败门槛。候选自身记录目标三角形映射；不同分支的映射可能不同。
合格结构提供受约束INCAR/KPOINTS等输入，诊断结构标有`DIAGNOSTIC_FAILED.txt`，
不提供可运行VASP输入。菜单正式写盘复用预览结果，不重新优化。

进度显示已完成/动态任务上限、接受/诊断计数、耗时和ETA；优化每约2秒报告活动。
跳过宽度会降低任务上限，组成补救会增加任务上限，最终上限等于实际完成量。

## 本次实际交付实例

`examples/surface06_v0.1.53/`包含用户333原子Au(111)对应的源POSCAR、已通过审计的
n=8结构、原始/旧版/新版周期俯视对照图和`verification.json`实测报告。
橙色为36原子内三角形，红色为三边，紫色圈标出最大空洞。
完整测试结果以仓库`HANDOFF.md`为准。

默认扫描及对照图可用
`python scripts/validate_surface06_release.py --old-poscar <旧结构POSCAR>`
在项目根目录复现，必须选择新的输出目录，脚本不会覆盖旧数据。

所有结果都是几何筛选后的弛豫初猜，不是稳定相、基态或23-on-22重构模型。
本功能不创建`vasp.lsf`，不提交任务，也不自动进行VASP计算。
