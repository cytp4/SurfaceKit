# 09→05 全结构绘图、自动忽略未收敛结果和基底补偿（v0.1.67）

## 收敛筛选

bulk、clean slab 和候选列表只供选择已收敛且可用的计算。未收敛、XML 异常导致收敛未确认的计算自动忽略，
不再要求接受未收敛结果。共有 ENCUT 在筛选后确定，不会被已忽略的候选触发 ENCUT 冲突。

如果某类必要参考全部不合格，会提示更换目录或取消。缺少有效 bulk/clean 参考时无法计算能量，
不能通过忽略必要参考而继续。引导 API 也不再通过旧 `accepted_unconverged` 参数纳入异常结果；
现有通用高级 `analyze_surface_thermodynamics` API 不改。

## 全部结构与最低包络

所有计算合格且组成/表面晶格相容的结构都会保留在图和表格中：

- 相图：全部曲线绘制，两端各最低 10 个结构的并集以深色和较粗线突出，其他曲线为浅色细线。
- 固定 rich/poor 对比图：所有结构的能量都绘制，较稳定的结构加深。
- 结构 ID 在同一次分析中一致；完整编号与目录对应关系见 `structure_index.csv`。
  图内独立映射区列出重点结构和最低包络所属结构，避免把全部长目录名塞入图例。

旧图中的 **All-candidate minimum 不是额外的结构**，而是在每个化学势下取所有结构表面巨势的最低值。
它可能全程属于一个结构，也可能在交点切换。现在直接在黑线区间标上结构编号；并列最低则同时列出编号。

`minimum_envelope_structures.csv/json` 给出区间上下限、结构编号、完整计算目录。
交点由一维仿射能量曲线计算，不仅按采样格点粗略划分。相变交点两侧结构在端点处共同取最小值。

## 基底元素补偿与每吸附原子的平均能量

令 $s$ 为候选相对 clean slab 的表面超胞倍数，A 为基底元素，B 为吸附元素：

$$\Delta N_A=N_A^{candidate}-sN_A^{clean},\qquad
N_B=N_B^{candidate}-sN_B^{clean},$$
$$E_{corr}=E_{candidate}-sE_{clean}-\Delta N_A\mu_A^{bulk}-N_B\mu_B,$$
$$\bar E_{ads}=E_{corr}/N_B. $$

基底少一个原子时，补偿项为 $+\mu_A^{bulk}$；多一个则是 $-\mu_A^{bulk}$。
注意 bulk 每原子能量本身通常为负值，不能把该能量的绝对值代入。

**此平均值在基底数目改变时包含基底缺陷形成的代价，不是单独吸附在同一个缺陷 slab 上的纯吸附能。**
若要后者，需把同一缺陷 slab 作为 clean 参考。

二元化合物平衡的表面相图仍满足 $x\mu_A+y\mu_B=g_{A_xB_y}$，其中 $\mu_A$ 随 $\mu_B$ 联动。
按元素 bulk 补偿的平均吸附能采用固定 $\mu_A^{bulk}$，两者参考约定不同，不能混称为同一量。
因此保留表面巨势字段，并另行输出以下字段：

- `substrate_bulk_mu_ev_per_atom`
- `substrate_bulk_correction_ev`
- `bulk_compensated_adsorption_energy_ev`
- `adsorbate_count`
- `adsorption_energy_ev_per_adsorbate`
- `adsorption_normalization` / `adsorption_energy_reference`

没有新增吸附原子（$N_B\le0$）的 clean/纯空位结构，平均吸附能留空，不做除零或伪造数值。

## 图片与数据

- main、`rich/`、`poor/` 的 CSV/JSON：每个适用结构的补偿及平均值。
- `adsorption_energy_per_atom.png/pdf`：固定参考点的所有平均值（rich/poor 各自输出）。
- `adsorption_energy_per_atom_vs_mu.png/pdf`：扫描中每个适用结构的平均能量随化学势变化。
- `chemical_potential_grid.csv`：每个化学势点、每个结构的平均值及原有表面巨势。
- `minimum_envelope_structures.csv/json`：表面巨势最低包络对应的结构和区间。

38 项相关测试通过；只修改/验证 09→05 引导分析及其绘图辅助代码，未改动其他模块。
