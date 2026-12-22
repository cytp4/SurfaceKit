# 06 Surface Symmetry / Wallpaper Group：输入胞工作流

## v0.1.39 可选轨道池、固定自由格点与计数报告

- ASU 中的完整轨道均为可选占据；旋转中心或其他特殊位置不会被自动设为必选。
  可通过 seed ID、ID 范围和位点族限制组合池。若 K 等于过滤后的全部轨道数，界面
  会明确提示所有轨道及其位点族都必然出现。
- `physical_snap_grid` 直接按完整标准物理轨道之间的二维 PBC 距离稀疏化。只要请求群
  下存在闭合标准轨道，即使间距大于 ASU 尺寸也至少保留一个轨道。
- `lattice_aligned_grid` 创建后写入带稳定 `grid_id` 的锁定 catalog。后续更换元素、
  高度模式或占据数量时复用同一整数格点和横向坐标；只有明确创建新 grid 才改变
  分割数。晶格、群、原点或 orientation 不兼容时拒绝复用。
- 菜单显示 M、元素容量、轨道重数与展开大胞容量。运行目录新增
  `configuration_count_report.md/json`，记录闭式组合公式、一般生成函数
  `P=product_s(1+sum_e x_e y^m_s)` 及各筛选阶段的结构数。

## v0.1.38 请求群固定、物理 ASU 与 bitset 查重

- 普通菜单的标准物理位点与 snap 模式始终保持用户请求的 wallpaper group，不再在
  `p6mm` 不兼容时降为 `p1`。程序联合搜索 metric-compatible orientation 与物理原点，
  但只保留能在请求群下逐轨道闭合的标准位点。
- catalog 的每一行都是请求群 ASU 内的一个唯一代表；完整轨道才覆盖整个输入胞。
  top、bridge 必须映射到同类标准位点；fcc/hcp 可在同一轨道中互换并标为
  `mixed_hollow`，同时记录每个像的真实堆垛类型。
- snap 模式只在请求群 ASU 内采样，并只吸附到已通过完整轨道检查的标准物理位点；
  不通过降群、移动个别像或转成普通位置完成闭合。
- `lattice_aligned_grid` 明确是添加吸附原子的 `free_grid`，不会替换或移动 slab 原子。
  整数网格必须在请求群下闭合；衬底仅参与吸附高度和安全距离检查。
- ranked-limit 使用元素/高度/轨道占据 bitset 与完整 seed permutation 生成规范指纹，
  不再创建 SQLite；只有 exhaustive 模式使用 SQLite 流式索引。模式 1/2 的指纹保留
  标准位点族，模式 3 使用整数 grid ID，默认仍不调用 `StructureMatcher`。

## v0.1.37 标准物理位点、稀疏吸附位点与基矢规则格点

- 06→03 的普通交互入口现在提供三个互不混淆的 seed source：完整标准
  `top/bridge/fcc_hollow/hcp_hollow`、按间距采样后吸附到最近标准物理位点、以及
  完全不依赖衬底横向原子分布的基矢同向规则格点。旧 API/CLI 名称
  `fixed_spacing_grid` 仍保留兼容。
- 标准物理位点直接由恢复出的理想 1×1 表面点阵构造。top 是点阵原子位置，bridge
  是最近邻边中点，两个三角中心再依据第二、第三层堆垛严格区分 fcc/hcp；实际弛豫
  slab 只用于支撑键长、高度和安全距离，不再把百分之一埃的弛豫偏移枚举成新位点。
- 若输入大胞的 metric 允许群不能保持所选物理位点族，程序联合搜索合理对称原点和
  same-cell subgroup，自动采用保持全部所选位点族的最高阶群。输出同时记录 requested
  group、effective physical group、每个位点族各自的最高兼容群和降群原因；不会移动
  吸附原子或混合 fcc/hcp 来伪造原群。
- `physical_snap_grid` 先在 ASU 按请求间距稀疏采样，再吸附到最近标准物理位点；重复
  命中只保留一次，并记录采样坐标、最终物理位点和 snap distance。
- `lattice_aligned_grid` 的两条网格向量严格平行输入 POSCAR 的 a/b，保持原夹角；六角、
  方形采用相同分割数，矩形可分别分割。分割数向安全方向调整，使实际最短格点距离
  不小于请求值，并报告整数 grid index、分割数和实际间距。
- 横向间距可取多元素共价半径的最大安全值、手工值或参考 POSCAR 最近邻距离；参考
  中缺少的元素对单独回退到共价半径。横向密度与吸附物—衬底高度相互独立，高度仍
  使用 `radius_scan/manual height/reference bond`。
- 三种模式继续复用 v0.1.36 的流式组合搜索、冲突剪枝、ranked-limit/SQLite exhaustive
  和顶层+吸附层规范指纹；普通流程不调用整块 slab 的 `StructureMatcher`。

## v0.1.36 组合流式搜索、计数范围与严格物理位点

- `seed` 是 ASU 内一个不等价代表点，`orbit multiplicity` 是该点经 wallpaper 操作展开后在输入大胞中的原子数；`u/v` 是输入胞分数坐标。元素可行性同时报告绝对 z、距顶层高度、最短基底距离和失败原因。
- 逐元素 ASU 轨道数支持精确值、`MIN..MAX` 和 `all`。界面在输入前显示各元素独立可用范围和现有轨道重数，并同时审计 ASU 轨道组成与最终大胞元素组成。
- 旧实现会物化 `list(combinations(...))`：28 个 seed 的 Au=3/Te=3 即 7,534,800 个分配，86 个 seed 的 5+3 轨道更会导致 OOM。当前实现以冲突图和带计数剪枝的惰性回溯搜索，拒绝原因只保留累计值与少量样例。
- `ranked_limit` 在运行时要求输出上限，按最短吸附物距离、支撑键 RMS、平均轨道距离和确定性指纹排序；`exhaustive` 用 SQLite 唯一索引流式保存，不把全部候选放入内存。超过 100,000 个理论分配需明确授权。
- 普通菜单的 physical-sites 使用严格同位点策略：所有轨道像必须保持同一 top/bridge/fcc/hcp 家族。高级 API/CLI 仍可显式选择 `symmetry_priority` 兼容模式。
- 顶层加吸附层的规范指纹继续负责快速对称去重，不调用整 slab `StructureMatcher`。

## v0.1.35 两阶段 seed、特殊轨道与逐元素计数

- 06→03 现在先按元素、高度模式和几何阈值建立一次可行性 catalog，写出
  `seed_feasibility.json/csv` 并在菜单中显示 seed 编号、坐标、位置分类、轨道重数及
  每种元素的推荐高度；用户查看后才选择组成，同一轮不重复搜索或拟合。
- fixed-spacing grid 默认把一般内部网格与旋转中心、镜/滑移线采样点及 ASU 边界合并。
  每个点仍由完整 wallpaper 操作求真实轨道重数；p6mm 因而可同时出现
  1/2/3/6/12 重数，不再把所有 seed 都当作一般位置 12 重轨道。
- 数量支持三种语义：总 ASU 独立位点数 K、逐元素独立位点数（如 `Au=2, Te=3`）和
  高级的最终输入胞原子数 N。逐元素 K 模式保证同一 seed 不重复占据，并在候选
  metadata 中同时记录 ASU 轨道数与展开后的各元素实际原子数。
- 默认查重基准为真实最表面一层加吸附层。程序识别保持顶层元素/二维坐标/高度的
  内部平移和点操作，预计算其对 seed 轨道的映射，再用元素、共同高度和占据形成规范
  指纹；普通流程不调用整 slab `StructureMatcher`。
- N 模式提示改称 `composition-allowed counts`；高度失败、自冲突、不可用元素分配、
  轨道间冲突和顶层联合重复分别统计，不再把一个根因累计成两个独立失败。
- 超过 100 个合格结构时菜单二次确认；CLI 必须加 `--allow-large-output`。确认后全部
  写出，不按旧的 100 个上限静默截断。

SiMatKit v0.1.29 在保留原有原子最小周期分析的基础上，增加了以输入
POSCAR 的 `a/b` 基矢为二维平移胞的分析和表面装饰工作流。

## v0.1.34 网格支撑、K/N 计数与组合缓存

- `fixed_spacing_grid` 是一般二维装饰坐标，不再伪装成 hollow 位点。每个轨道像保持其
  横向坐标，并使用最近的顶层原子作为单一支撑来拟合共同高度。
- `physical_sites` 默认采用 `symmetry_priority`：命中同族真实位点的像使用
  top/bridge/hollow 对应的 1/2/3 个支撑；未命中的像作为 `transformed_general`
  使用最近顶层支撑。严格的同位点闭合仍可通过高级策略启用。
- 生成数量可按 ASU 独立轨道数 `K` 或最终吸附原子数 `N` 选择。一个 ASU seed
  展开成一个完整 wallpaper 轨道，因此最终原子数是轨道重数之和，并不等于 `K`。
  `N` 模式只选择重数和严格等于目标值的不同轨道子集；无精确解时列出可实现值。
- 每个唯一 `(seed, element)` 的共同高度只拟合一次。单轨道自冲突和轨道间距离冲突
  在组合构建前缓存并剪枝；普通流程仍使用 wallpaper 占据指纹去重，不调用
  `StructureMatcher`。
- 审计分别记录 `orbit_variant_rejections`、`self_conflict_rejections`、
  `combination_rejections` 与 `fingerprint_duplicates`。理论元素分配数不再因重复计算
  高度失败而翻倍。

在 323 原子 Au(111) 回归 slab 上，`Au Te + p6mm + grid + K=1` 得到 16 个候选；
`B O + K=2` 的理论分配数为 `C(21,2)×2²=840`，高度拟合仅 42 次并得到 73 个候选。

## v0.1.33 统一生成入口与快速去重

菜单 06 现在连续编号：01 分析、02 ASU、03 ASU adsorption seeds / symmetry-constrained structures、04 汇总、05 记录。06→03 使用独立 ASU 轨道数 `K` 区分任务：`K=0` 只生成 catalog；`K=1` 为每个 seed 和每种元素生成一个完整 wallpaper 轨道；`K>1` 枚举恰好 K 个独立轨道及全部元素分配。输入的 1–5 种元素是轨道可用元素集合，不是结构中轨道数量。

普通 06 工作流不再对数百原子的完整 slab 反复运行 `StructureMatcher`。程序在构造 Structure 前，将新增原子的二维周期坐标、元素、实际高度和轨道占据在全部 wallpaper 操作下规范化，并用字典序最小表示去重。输出记录 `dedup_method=wallpaper_occupancy_fingerprint`、去重耗时和重复数，兼容字段 `dedup_matcher_comparisons` 为 0。323 原子回归结构上，原有约 18.7 秒的 matcher 阶段降低到约 0.01–0.11 秒，同时消除了 Selective Dynamics 属性警告。

高度菜单与 05→01 对齐：默认 `radius_scan`，并保留 manual height 与 reference POSCAR bond length；高级 API/CLI 仍可使用 `manual_bond`。每个完整轨道的全部对称像共同拟合同一个高度，并一起接受支撑键和短接触验证，不能满足时拒绝整个候选，避免破坏所选 wallpaper 对称性。

## 两种分析基准

- `atomic_primitive`：搜索 slab 表面 motif 的内部平移，验证元素、面内位置和
  高度，给出实际原子结构确认的 wallpaper group。该模式保持 v0.1.28 的 API
  默认行为和输出含义。
- `input_cell_metric`：不约化输入胞，不加入内部平移余类，只根据输入 `a/b`
  的长度和夹角列出度规允许群。所选群约束新增装饰原子，不表示原 slab
  必然具有该群。**该模式完全不检查表面原子分布**：不搜索内部平移、不做
  原子 motif 匹配，因此列出的每个度规允许群都是可用的，不存在
  confirmed/rejected 之分，也不输出 substrate 原子确认结果。

因此，如果一个六角输入胞内含 111 个最小表面原胞，`atomic_primitive` 会报告
111 个平移余类；`input_cell_metric` 的平移余类只有 identity。后者的 p6 ASU
面积是输入胞面积的 `1/6`，不是 `1/(111×6)`。例如 `a=b=30.97 A`、
`gamma=120 deg` 的六角胞在 `input_cell_metric` 下只返回基矢允许的 7 个群
`p1, p2, p3, p3m1, p31m, p6, p6mm`（`p6m` 是 `p6mm` 的别名），与表面原子的
排布无关。

## 菜单 06

1. 分析 slab：`atomic_primitive` 输出度规允许群与 substrate 原子确认群；
   `input_cell_metric` 只输出基矢允许群，并标注 substrate 原子对称性为
   `not_evaluated`，界面不再显示原子确认或原子拒绝信息。
2. ASU：在输入 fractional `a/b` 坐标中生成紧凑 ASU、所有等价变体、旋转中心、
   镜线和滑移线。可以选择 `(0,0)`、胞中心、表面原子或手工原点，以及兼容的
   basis orientation。不会生成截断 slab。
3. Seed catalog：`physical_sites` 取真实 top/bridge/fcc-hollow/hcp-hollow 位点
   作为**种子**，再按所选群生成完整轨道；`fixed_spacing_grid` 在真实晶格度规的
   ASU 内生成通用装饰点。两类位置不会在一个 catalog 中混用。
4. 多元素装饰：选择恰好 K 个 ASU 独立轨道。一个完整轨道只能使用一种元素，
   不同轨道可以分配不同元素。程序枚举全部空间组合和元素分配，只去除完全相同
   的周期占据指纹。
5. 汇总 JSON/CSV 和已有 PNG/SVG。
6. 查询 `surface_symmetry.*` 工作流记录。

原「Same-cell subgroup」入口（原 06→03）已从菜单与 CLI 移除；库函数
`build_same_cell_subgroup_bundle` 与 `surface_workflow.symmetry2d.same_cell_subgroups`
仍保留供脚本调用。

## physical_sites：种子轨道与严格模式

`input_cell_metric` 的语义是「所选群只约束**新增**装饰原子，不要求基底本身具有
该群」，因此物理位点只是种子，**不要求基底位点池在所选群下闭合**：

- 每个 seed 记录质量标注：`orbit_image_match_fraction`（轨道像在
  `xy_tolerance_A` 内命中同一 top/bridge/fcc/hcp 位点族的比例）、
  `orbit_max_image_deviation_A`、`orbit_max_image_deviation_ratio`
  （相对 d_NN）与 `physical_site_orbit_exact`。
- 载荷记录 `physical_site_pool_size`、`physical_site_d_nn_A`、
  `physical_site_match_tolerance_A` 与 `physical_site_orbit_summary`。当轨道像
  命中率中位数低于 0.5 时给出 warning，提示这些位置是「受对称性约束的位置」，
  而非真正的基底吸附位点，并建议更换对称原点。
- `strict_physical_orbits=True` 恢复旧行为：轨道像必须全部命中同位点族，否则拒绝。

**对称原点很关键。** 若原点不是表面对称格的真实旋转中心（例如六角胞用 `(0,0)`），
群操作会把位点旋到非位点处，命中率极低，严格模式下会拒绝全部候选。菜单的
「5 auto」会以「抽样轨道的最大偏差中位数」评分，从 `(0,0)`、胞中心与去重后的
顶层原子投影中选出最优原点，并把候选得分表写入
`symmetry_origin_candidates`。

## 06→04 多元素、键长窗口与结构去重（v0.1.32）

### 多元素（最多 5 种）

- `Adsorbate elements` 接受 1–5 个元素（空格或逗号分隔），例如 `H O`；超过 5 个
  直接报错。
- 写出语义为「**每个被接受的 inequivalent seed × 每个元素各一个单吸附物结构**」，
  共 N×M 个候选；每个工作目录名与 `case_info.json` 都记录元素。多原子共吸附
  （K 个独立轨道 × 元素分配）仍由 06→05 负责，两个菜单职责不重叠。

### 键长/高度自适应（复用 05）

- 高度模式与 05/06→05 一致：`manual_height`（默认，固定高度）、`radius_scan`
  （按吸附物与其真实支撑原子的共价半径拟合，可加 `height_sampling_policy=scan`）、
  `reference_bond`（从参考 POSCAR 提取键长）、`manual_bond`（显式键长）。
- **键长容差窗口**：`bond_length_tolerance`（默认 0.10）与 `bond_length_steps`
  （默认 5）把目标键长按 `1 + tol × linspace(-1, +1, steps)` 缩放，默认得到
  0.90/0.95/1.00/1.05/1.10 五档，从而在默认键长与衬底不匹配时仍能给出可用的
  起始结构。`tolerance=0` 或 `steps=1` 退化为单值。
- grid spacing 支持 `auto`：按最大吸附元素的共价半径取 `max(2.0, 2.2 × r_max)`。
- 每个写出结构记录 `bond_scale`、`height_mode`、`target_bond_length_A`、
  `support_bond_rms_A` 与最小吸附物–衬底距离。

### 结构几何去重

- 生成结构在写出前统一去重：先按廉价刚体不变量（元素组成、吸附物到位点的最近
  距离多重集、相对顶面的高度、晶格参数）分桶，再对桶内代表调用 pymatgen
  `StructureMatcher` 确认平移/旋转等价。
- 保留确定性顺序中的**首个**代表，被合并项写入 `duplicates`（含 `duplicate_of`）。
  载荷报告 `considered_structures`、`duplicate_count`、`dedup_matcher_comparisons`
  与最终写出数；`max_output_structures` 只限制写出数量。
- 容差刻意取紧（`ltol=0.05`、`stol=0.05`、`angle_tol=1`）：所有候选共享同一基底，
  只有吸附物落点可能不同，差异超过百分之几埃就是不同的弛豫起点，不能合并。
- 06→05 也在原有参数指纹之外叠加同一套几何去重。

### 支撑原子数修正

06→04 的物理位点枚举此前用硬编码的 4 个支撑原子，导致 bridge/hollow 位点把
次近邻也算进键长拟合，使 `manual_bond` 的高度搜索塌缩到顶面。现在按
`surface_site_neighbor_count(raw_site_type)` 取支撑（top=1、bridge=2、hollow=3），
键长窗口因此能产生真正不同的吸附高度。

## 高度、约束和 VASP 输出

装饰结构复用 adsorption 工作流的 `radius_scan`、`reference_bond`、
`manual_bond` 和 `manual_height`。同一轨道的所有像共享元素、法向高度和
Selective Dynamics。原 slab 坐标不移动，来源 Selective Dynamics 可逐原子
保留，新增原子为 `T T T`。

每个合格组合写入独立的完整 VASP 工作目录。程序不生成 `vasp.lsf`，不提交
作业；提交仍由菜单 08 管理。`decoration_symmetry_confirmed` 始终为 `true`，
因为装饰层是按所选群构造的；`input_cell_metric` 模式不评估基底原子排布，
因此 `substrate_symmetry_audit` 记为 `not_evaluated`，
`full_combined_symmetry_confirmed` 为 `null`，以免把未评估当作已确认。
`atomic_primitive` 模式仍分别报告 substrate、decoration 和 combined 对称性。

## Python API 示例

```python
analysis = analyze_surface_wallpaper(
    project,
    "POSCAR",
    analysis_basis="input_cell_metric",
)

asu = build_asymmetric_unit_bundle(
    project,
    "POSCAR",
    parent_group="p6",
    analysis_basis="input_cell_metric",
    symmetry_origin=(0.0, 0.0),
    basis_orientation="standard",
    analysis_payload=analysis,
)

## v0.1.40 chemical validity layer

`lateral_spacing` is only the resolution of the seed catalog. It must never be
interpreted as the minimum allowed adsorbate separation. The generator resolves
element-pair hard minima, targets and bond windows and applies a complete 3D
periodic audit to each orbit, each orbit pair and the final output geometry.

The default policy is `element_aware`; `legacy_global` is available only for
reproducibility. The optional `p_au_au111` profile and `guided` topology policy
support broad pure-P/P-Au searches without asserting a unique composition or
ground state. Use `strict` only when the configured coordination and connected
network are research requirements. Full usage and output fields are documented
in `ASU_ADSORPTION_CHEMISTRY_CONSTRAINTS.md`.

result = generate_symmetry_adsorption_structures(
    project,
    "POSCAR",
    wallpaper_group="p6",
    analysis_basis="input_cell_metric",
    site_pool="physical_sites",
    independent_orbit_count=2,
    adsorbate_elements=("H", "O"),
    combination_policy="all",
)
```

生成的结构是 VASP 弛豫初猜。所选 wallpaper group 对装饰层的数学约束不等于
该构型具有最低能量，也不保证弛豫后仍保持该对称性。
