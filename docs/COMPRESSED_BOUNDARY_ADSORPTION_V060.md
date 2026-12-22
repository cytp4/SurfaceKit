# 05→04 压缩三角形表面吸附（v0.1.60）

入口：`05 Adsorption Structure Generation → 04 Boundary-aware adsorption on compressed triangles`。
用于 04→05 的两个压缩三角形及三条空带结构；原 05→03 不变。

## 操作

1. 默认递归查找当前项目 `generated/surface_triangle_contraction`。
   也可输入单个候选目录、`surface_triangle_contraction_info.json` 或包含多个候选的上级目录。
2. 输入一个编号、多个编号、范围或 `all`，例如 `1,3-6`。所有来源共享后续设置。
3. 输入元素，选择分区域吸附（默认）或整体协同 √3 吸附。
4. 继续使用 03 的位点、精确计数、区域多选、键长参考、高度扫描和距离设置。
5. 查看每个来源的候选数与拒绝原因，再确认写出；超过安全阈值时再次确认，不静默截断。

## 压缩适配

- 只读取通过原构造验证的审计 POSCAR。诊断结构、坐标与审计不一致的文件不作为输入；不读取 CONTCAR。
- 从实际坐标和整数索引拟合两个域各自的压缩基矢与原点。
  周期胞未缩小，因此不能用全胞平移当作压缩点阵的整数平移。
- 域内 √3/2×2 使用局部点阵；按实际占据邻接识别内部和外围，包含原模块的规则外围补充排。
  已变成内部的原外围原子可以支撑内侧 hollow。跨域空带不属于理想域内部。
- 空带吸附从两侧真实、有序边缘编号构造四支撑几何中心，沿边仍为“用两个、跳过一个”。
  三条边由同一 C3 操作关联，高度沿法向拟合，不横向移动以掩盖冲突。
- 保留 03 的全局单相位家族及局部 C3 关联、支撑不共享家族。局部家族不是全域单一 √3 相位，
  相位交界空位保留审计；所有通过硬筛选的有限位点池组合仍完整输出。
- fcc/hcp 在分区域模式中仍参考实际次表层堆垛；压缩后不承诺每种堆垛分类都有可用 C3 相位。
  整体协同模式枚举 hollow 子晶格，不要求用户预先区分 fcc/hcp。
- 所有距离采用压缩后实际坐标；用于 √3 和顶角间距的 dNN 是实际压缩最近邻距离。
  元素共价半径和的安全下限不随基底压缩而降低。

## 输出和限制

默认输出：`generated/adsorption/compressed_boundary/batch_<时间>/来源标识_短指纹/...`。
每个合格构型包含 POSCAR、INCAR、KPOINTS、POTCAR、CIF、XYZ、JSON，以及
`top_view.png`、`periodic_top_view.png`（保留旧图片别名）。PNG 显示实际吸附坐标和压缩三角形。
批次 CSV/JSON 记录成功与失败来源；只失败时写诊断清单，不写可提交结构。

原 slab 坐标、晶胞和 Selective Dynamics 保持不变；新增原子自由，无原 SD 时不强制添加。
不运行预弛豫，不生成 LSF，不提交。实际 POTCAR 仍由用户本机配置提供。
允许批次中个别来源没有合格结构：空带过宽、hollow 相位/支撑冲突等不会通过放宽规则绕过。
所有结果仅是 VASP 弛豫初猜。

## 输出前筛选（v0.1.61）

搜索完成后，写文件前先显示本批次全部候选的实际吸附原子数及各数量对应的构型数。
输入单值、多个值、包含端点的范围或 `all`，例如 `21`、`18 21`、`18,21-24`。
范围只选其中实际存在的数量，不要求范围内每个整数都有构型。无可用值时重新提示。

随后显示数量筛选后的边缘 hollow 支撑类型统计，并选择：

- `1 all`（默认）：不按位置类型筛选。
- `2 nonshared`：所有靠空带的域内 hollow 均不与空带吸附物共享基底支撑原子（图1）。
- `3 shared`：所有靠空带的域内 hollow 均与空带吸附物共享基底支撑原子（图2）。

依据实际支撑编号分类，不根据 PNG 或构型族名称猜测。这里“成键”仅指几何支撑判据。
同一结构含两类位置时标为 `mixed`；没有空带吸附物或相关 hollow 时标为 `not_applicable`。
这两类仅在 `all` 中保留，不误归入上述两种单一类型。不存在的类型提示重新选择。

筛选针对完整构型，不删除吸附原子、不改变 C3/坐标/高度；先预览再写出复用原搜索结果。
输出超过安全阈值的确认按筛选后的数量进行。默认连续两次回车与原版全部输出一致。
JSON 的 `output_filter` / `output_filter_audit` 记录筛选值、原始候选编号和支撑分类。
Python 可用 `output_filter_inventory(preview)` 和
`filter_compressed_preview(preview, counts='18,21-24', edge_support='nonshared')` 获得筛选后的预览，
再把它的 `_prepared_batch` 传入原批量写出接口。

## Python

```python
from surface_workflow.workflows.adsorption_compressed import (
    compressed_candidate_sources, generate_compressed_adsorption_batch,
)
sources = [r['workdir'] for r in compressed_candidate_sources(project)]
preview = generate_compressed_adsorption_batch(
    project, sources, adsorbate_element='Te', adsorption_mode='coordinated_r3',
    bond_length_mode='radius_scan', preview_only=True,
)
# 检查数量及拒绝原因后，复用本次预览，不重复搜索。
result = generate_compressed_adsorption_batch(
    project, sources, prepared_batch=preview['_prepared_batch'], allow_large_output=True,
)
```

单来源 API 为 `generate_compressed_boundary_adsorption(project, source, **settings)`，
其吸附设置沿用 `generate_boundary_aware_adsorption` 的严格区域/协同参数。
