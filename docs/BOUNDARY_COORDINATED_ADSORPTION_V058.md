# 05→03 多来源与整体协同 √3 吸附（v0.1.58）

## 操作方法

1. 在 Generated 或 Manual 中选来源。Manual 可输入候选目录、
   `surface_slip_info.json`，也可输入包含多个候选的父目录。
2. 候选选择支持 `1`、`1 3`、`1,3-6`、`all`；范围含端点，重复编号去重。
3. 输入一种吸附元素，再选择模式：
   - `regional`（默认）：原分区域吸附，原区域 1/2/3 和 all 的语义不变。
   - `coordinated_r3`：整体协同，空带先行、两域完整 √3 铺设、最后补充顶角。
4. 高度默认 radius_scan 推荐值；可选三高度扫描、参考 POSCAR、手动键长/高度。
   顶角最近吸附邻居范围默认 `0.9√3 … 2.2 dNN`，可在高级选项调整。
5. 先查看每个来源的组合数、相位数与拒绝原因，再确认写出。超过阈值（默认100）
   须额外确认；确认后不截断。来源无解不阻断其他来源。

所有选择的来源共享设置，但独立构造，绝不混合不同 slab 的原子。

## 协同规则

- 空带位点使用两侧各两个连续边缘原子，投影固定为四支撑周期展开后的中心。
  沿边为“用1、2，跳过3；用4、5，跳过6”，枚举不同起始相位/相向配对。
  三条边由来源同一个 C3 操作关联；中段不得任意漏放，顶角尾段单独处理。
- 跳过的两侧边缘原子各须有相向的 inward hollow 锚点。
  两种 hollow 子晶格分别尝试；每个域只选一个 √3 相位，填满全部合法位点。
  不退化为普通 C3 位点子集，不为避碰删除内部吸附物。
- 顶角两排近邻范围内，从三/四支撑几何中心构造有限位点池。
  全部完整 C3 轨道按冲突和最近邻间距检查，保留所有不能再增加合法轨道的组合。
  这称为“包含极大”，不等同于只选原子最多的一组。
- slab 坐标、原子数与 SD 不变；新增原子自由。新模式不读取 CONTCAR、
  不做预弛豫。完整来源与吸附图案均须通过严格 C3 检查。
- 键长采用原有半径和/参考值及安全区间；不无限放大键长强行接受过宽空带。
  几何支撑不等于已经证明化学成键或热力学稳定。

## 输出与无解

批次保存于指定根目录的 `batch_<时间>/`，其下为“来源标识_短指纹”目录。
每个合格 case 包含完整 VASP 输入、CIF/XYZ、区域 XYZ、case_info.json 和
`adsorption_top_view.png`。批次 `batch_summary.json/csv` 记录成功和跳过来源。
不生成 LSF，不提交作业。全部无解时仅写诊断清单，不写可提交结构。

case 的 `adsorption_geometry_score` 记录空带相位、四支撑编号、跳过的两侧原子、
两域 √3 相位、顶角轨道与 C3 残差；targets 记录逐位点支撑及键长审计。
图片只用于看图，所有判断以坐标/metadata 为准。

并非每个来源都有解：例如某些 C3 中心会轮换三种 hollow √3 相位，
因而不存在单相位闭合的完整域内铺设；这种情况下明确拒绝，不能靠混相位凑解。
接缝已有原子也可能阻挡四配位规则；原子不被删除或移动来迁就吸附。

## Python API

```python
from surface_workflow.workflows.adsorption_boundary_batch import generate_boundary_adsorption_batch

preview = generate_boundary_adsorption_batch(
    project, candidate_directories, adsorbate_element="Te",
    adsorption_mode="coordinated_r3", preview_only=True,
    bond_length_mode="radius_scan", height_sampling_policy="recommended",
)
# 查看各来源诊断和 combination_count 后，再明确授权写出。
result = generate_boundary_adsorption_batch(
    project, candidate_directories, prepared_batch=preview["_prepared_batch"],
    allow_large_output=True,
)
```

单来源 `generate_boundary_aware_adsorption(..., adsorption_mode="coordinated_r3")`
同样可用；默认仍为 regional。`junction_spacing_ratios=(0.9*sqrt(3),2.2)`
可在新模式调整顶角间距。不更改旧 CLI 参数，本次新入口为菜单和 Python API。
预览中的 `_prepared_batch`/`_prepared_plan` 是内存对象，不作为磁盘 JSON 使用。
