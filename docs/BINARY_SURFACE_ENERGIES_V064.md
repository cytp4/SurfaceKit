# 09→05 元素引导的吸附能与表面能分析（v0.1.64）

## v0.1.65 路径与参考库修复

- 允许只读访问项目外的 `~/surfacekit_data/opt_bulk`，支持绝对路径、`~`、相对路径和带引号路径。
  此前错误来自复用了限制项目根目录的公共路径解析器；其他菜单的路径限制不改。
- bulk 先按材料目录的化学式前缀匹配：`Au_Fm-3m225_primitive` 对应 Au，
  `Te_P3121152_primitive_conventional` 对应 Te，`Te2Au_C2m12_primitive` 对应 Au–Te 二元体系。
  化学式中元素排列顺序不影响匹配；不同计量比的化合物仍由用户选择。
- 目录名称只作预选；POSCAR/CONTCAR 组成、OUTCAR/INCAR 中实际 ENCUT 和最终 E0 才是计算依据。
  多个材料参考仍先选共有 ENCUT，再选具体计算。
- 无法从目录名匹配时回退到实际组成递归查找。没有可用结果时列出子目录，可输入编号、目录名、
  新路径，或 `0` 取消，不因项目外路径直接退出。只有输入文件、没有计算输出的目录不能提供能量。
- 所有分析输出仍留在当前项目；不改写外部参考库。

本次只改 09→05；03→05 仅改菜单名称，增加 `opt_bulk library`，归档行为不变。

## 使用步骤

1. 输入表面/衬底元素或化学式（例如 `Au`、`Cu2Te`），再输入吸附元素（例如 `Te`）。
   当前引导菜单只处理合计两个不同元素的体系；三元及以上留待后续。
2. 选择化学势：默认吸附元素 bulk-rich；二元化合物平衡的一维扫描；或固定 poor。
   纯元素衬底的默认 rich 模式不强制要求化合物参考，可另选化合物平衡。
3. 从 `~/surfacekit_data/opt_bulk` 递归查找两种单元素 bulk，以及扫描所需二元化合物。
   也可输入任意计算目录或上级目录。按实际 CONTCAR/POSCAR 组成过滤，不靠文件夹名称判断。
   只列出有可读取结构和最终 E0 的计算；不把尚未计算的 VASP 输入当作能量数据。
4. 程序先求各类参考的共有 ENCUT，默认建议最大的共有值，再选具体计算。
   同一组成/ENCUT 下优先展示已收敛且每原子能量较低的参考；仍须确认它确实是所需稳定体相。
   若没有共有 ENCUT，可手选不一致结果，但必须明确同意；默认取消。
5. clean slab 优先在 `~/generated/surface`；该目录不存在时默认当前项目的
   `generated/surface`。候选优先当前项目 `generated`；均可手工更换目录并递归查找。
   候选支持数字、列表、`1-3` 范围和 `all`。只选择表面计算，不把 bulk 计算混入候选。
6. clean slab 和候选逐一核对 ENCUT。未知/不同值默认停止，用户明确继续才写入 override 审计。
   OUTCAR 实际 ENCUT 优先，缺失时读取 INCAR；两者不同时列出警告。
7. 未收敛计算默认不参与，可逐项明确接受。选择对称面策略及总面数/受影响面数后确认分析。

## 二元范围与参考态

令 A 为另一种元素，B 为吸附元素，选定化合物为 $A_xB_y$。
能量先换算到**每个最简化学式**，而非除以全部原子数：

$$\Delta H_f=g_{A_xB_y}-x\mu_A^0-y\mu_B^0,$$
$$\Delta\mu_B\in[\Delta H_f/y,0],\qquad
\Delta\mu_A=(\Delta H_f-y\Delta\mu_B)/x.$$

- B-rich：$\mu_B=\mu_B^0$，即 B 的纯元素 bulk 每原子能量。
- B-poor/A-rich：$\mu_A=\mu_A^0$，此时 $\Delta\mu_B=\Delta H_f/y$。
- 化合物平衡过程中 A 的化学势随 B 变化；不把 A 同时固定为纯元素值。
- 正形成能意味着所选化合物对元素分解不稳定，不能构造上述稳定区间，程序拒绝。
- 这些是**选定化合物 + 两个元素析出上限**的边界；其他竞争化合物可能进一步收紧范围。
  不能把任意选定的化合物称为已验证的完整相图稳定体相。
- 不选化合物的 rich 模式是独立纯元素参考下的吸附/缺陷能计算，不宣称化合物平衡。
- 相同 ENCUT 只是必要检查，不能替代相同泛函、POTCAR、磁态、k 点与收敛精度核查。

方法参考：[Bernd Meyer, Surface Phase Diagrams from Ab Initio Thermodynamics](https://juser.fz-juelich.de/record/152605/files/FZJ-2014-02224.pdf)。
本版本仍只使用中性体系、0 K VASP E0，不自动引入温压、熵、ZPE 或带电修正。

## 输出与兼容

- 延用 `analysis/adsorption_surface_energies/<clean>_<timestamp>/` 与 `latest.json`。
- 主目录保留原有 CSV/JSON、一维相图 PNG/PDF；clean slab 自动加入相图作为零相对能基线。
- `rich/`、`poor/` 各含能量表格和 PNG/PDF 对比图。只有元素参考时仅有 `rich/`。
  固定端点图是能量排序对比，不冒称额外的二维相图。
- metadata 记录最简式、每胞化学式数、形成能、绝对及相对化学势、全部 ENCUT 与明确 override。
- 相图比较的是相同 clean 参考下的每受影响面积相对巨势；上下表面未知时只给平均表面能和相对变化。
- 旧 `analyze_surface_thermodynamics` / `analyze_adsorption_energies` API 不变，包括原有多元/二维高级接口。
  新菜单暂不提供二维相图；不改其他生成模块和作业管理。

验证：13 项新增测试及 5 项原有表面热力学测试通过；只执行本模块专项验证。
