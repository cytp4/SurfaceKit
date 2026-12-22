# 09→05 目录选择、警告审计及相图改进（v0.1.66）

## 警告意味着什么

`UnknownPotcarWarning` 是 pymatgen 的 POTCAR 识别/校验信息未匹配其已知数据，
不等于 POTCAR 必定损坏，也不能据此证明文件正确。09→05 使用最终 E0 做热力学分析，
不会靠这个数据库识别提示计算能量。因此不再将此类长警告直接打印到屏幕，原文写入
`parser_diagnostics`，不改变 E0 或仅因此改变收敛判断。

`Float overflow (*******) encountered in vasprun` 表示 XML 中相应数值以星号输出；
`XML is malformed` 表示 XML 不完整或不合法，解析只获得部分结果。
这两类问题不能简单屏蔽后当作可靠结果。现在屏幕只给简短的需要复核提示，
原文保留在 JSON 审计；该计算标为收敛未确认，默认排除，必须由用户逐项明确接受后才参与。
能量仍从 OSZICAR/OUTCAR 读取；非有限数值不能参与。其余警告不会被全局屏蔽。

参考：[pymatgen VASP 解析器文档](https://pymatgen.org/pymatgen.io.vasp.html)。
本改动局限于 09→05 引导流程，不修改其他模块的结果读取或警告行为。

## 分层选择候选目录

从当前项目 `generated` 开始，只列出直接子目录，不立即递归列出所有计算：

```text
1 adsorption/
2 bulk/
3 surface/
4 surface_slip/
5 surface_triangle_contraction/
```

- 单个数字：进入该子目录，再看下一层。
- 多个数字或范围：选中这些目录及其全部后代计算。
- `all`：选择当前目录及全部后代计算。
- `c`：只选当前计算目录，不搜索下级。
- `u`：上一级；`p`：输入另一个目录；`0`：结束/取消。
- 选中后询问是否继续添加目录，默认 **no**。继续可添加其他树中的目录，重复计算自动去重。
- 选择目录后才读取计算数据；bulk 参考和 ENCUT 规则沿用前版。

## 每吸附原子的平均能量

对相对于面积缩放后的 clean slab 只增加吸附元素的结构：

$$E_{\mathrm{ads/atom}}=\Delta\Omega/N_{\mathrm{ads}}.$$

主结果及 rich/poor 的 `energy_results.csv/json` 增加：

- `adsorbate_count`
- `adsorption_energy_ev_per_adsorbate`，单位 eV/吸附原子
- `adsorption_energy_reference`，标明 rich 或 poor
- `adsorption_normalization`，说明分母及不适用原因

一维扫描主表给 rich 参考点的值，每个化学势点的值在 `chemical_potential_grid.csv`
的 `candidate_adsorption_energy_ev_per_adsorbate` 中，以结构编号为键。
clean、空位和同时改变基底组成的混合过程不被误称为纯吸附平均能；这些值留空，仍给总形成能。

## 图形和结构编号

- 一维相图只画 poor/rich 两端各最低 10 个结构的并集（不足 10 个则全部）。
  排序依据是每受影响面积的相对表面巨势，不是不同大小晶胞的总能。
- 不删除计算结果：全部结构、扫描数值及最低包络仍参与计算。黑色粗线是全部候选的最低包络。
- 曲线使用数字 ID；结合颜色及实线/虚线区分。简短图例在坐标轴外。
- 结构编号与相应计算目录的映射放在右侧独立区域，路径自动换行，不遮住曲线。
  `structure_index.csv` 给全部编号、完整目录、是否入选各端点最低 10 个及是否绘制。
- rich/poor 的图显示对应端点最低 10 个结构，表格仍保存全部。
  新增 `adsorption_energy_per_atom.png/pdf`，原有适用覆盖度图继续输出。
- 输出仍是 PNG 和矢量 PDF。编号在同次分析的主图、端点图和表格中保持一致。

## 验证范围

33 项相关测试通过，包含警告审计、明确接受损坏 XML 的路径、分层/追加/去重选择、
每原子归一化、相图端点筛选、长名称布局、旧热力学接口回归。
只验证相关分析模块，不运行无关工作流；发布包另做 SHA256、CRC、解压、导入和 CLI 版本检查。
