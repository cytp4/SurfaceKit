# v0.1.68：05 吸附位与 04/05 Selective Dynamics 审计

## 修复内容

1. **滑移后 hollow 类型**：先确认实际顶层三配位几何，再检查真正次表层。
   投影位于次表层原子上方为 hcp；位于次表层三角空隙上方为 fcc-type。
   滑移后不能继续假定 fcc 一定正对原来的第三层原子，更不能用第二层/第三层
   “谁更近”强行分类。无法可靠归类的畸变位点保留 `hollow`，不冒充 fcc/hcp。
2. **层识别**：05 内部按高度排序，避免 POSCAR 原子编号顺序、超胞复制或元素
   排序打乱分层。滑移/压缩区域利用 provenance 将抬高接缝仍归入表层，第二层
   从真正的 `deeper_layer` 原子确定。04 的公共函数和结构生成逻辑没有改动。
3. **固定标记**：03/04 的所有边界输出分支及预弛豫导出继承来源 SD；旧双原子/
   二聚体接口修复 `preserve_source` 只在准备阶段生效、最终输出丢失的问题。
   手动重设底层时只根据基底分层，不让新插入原子影响层数，也不冻结新插入原子。

普通单原子、集体吸附和边界吸附共享同一 hollow 判定。协同模式原本允许的通用
hollow 规则保持不变，不因缺少明确 fcc/hcp 标签而伪造标签或放宽 C3/√3 要求。

## 固定与坐标约定

- 用户先确认保留 05 来源基底的 F F T，随后追加要求修改 04 的生成约束。
  最终规则：05 不移动的基底保留来源标记；04 未改动原子保留标记，
  移动、替换及新增原子全部自由，不再额外生成 F F T 核心约束。
- 有 SD 时，所有新增吸附/嵌入原子输出为 `T T T`；来源的混合 T/F 逐原子继承，
  超胞复制及输出排序时一起传递。替位不是新增原子，继承被替换位置的标记。
- 来源没有 SD 且选择保留时，仍不写 SD；VASP 中这等价于所有原子自由。
- 01/02 的既有真空、晶胞正交化及底部整体平移功能没有取消。吸附前后相对于
  准备好的 `clean_slab` 不改变基底结构；03/04 直接保持审计 POSCAR 的坐标。
- 高级接口显式选择 `bottom_layers` 仍表示用户要求重新固定底层；普通菜单
  Existing slab 的推荐选项仍为保留来源。没有新增菜单或 CLI 参数。

## 结果可能与旧版本不同

修正后，某些旧称 fcc 的组合会被正确识别为 hcp。特别是原 n=6、up 回归样例：
旧层识别把接缝起伏误作次表层，其“fcc、√3、精确三个”组合实际是 hcp。
新的测试直接用次表层坐标投影验证 hcp，并确认没有合法 fcc+C3+√3 相位时明确
拒绝，不切换位点类型凑数。强压缩情况下，部分位点也可能只具有通用 hollow 意义。

局部堆垛判定的依据参见 [原始表面扩散研究](https://www.sciencedirect.com/science/article/abs/pii/S0039602800003538)
与 [涉及顶层堆垛滑移的研究](https://arxiv.org/abs/cond-mat/0205257)。本次只实现几何初猜判定，不代表吸附能或弛豫稳定性结论。

## 验证

05 专项 66 项全部通过（199.829 秒）。范围限定为改动及依赖路径：

- `tests.test_adsorption_registry_sd`：新注册位点、PBC、层序和 SD 回归。
- `tests.test_core.AdsorptionWorkflowTests`：01/02 和旧双原子/嵌入接口。
- `tests.test_adsorption_compressed`、`tests.test_boundary_coordinated`：03/04。
- `tests.test_surface_slip` 中仅选 11 个吸附接口、模板及写包测试；不运行 04 独立套件。

随后追加的 04 修改只影响 `surface_slip.py` 和 `surface_triangle_contraction.py`
的来源 SD 映射及写出逻辑，不修改搜索/几何算法。周期折回不算移动，删除原子
不使其他原子的标记错位。没有 SD 的来源不再自动增加固定底层。历史目录名
`flat_constrained` / `boundary_relax_constrained` 为兼容保留，metadata 的
`selective_dynamics_policy=preserve_source_release_modified` 表示新策略。
04 输出专项 10 项全部通过（20.420 秒），覆盖原子映射/替换/新增/周期折回、
无 SD、局域滑移写包、C3 批次及预弛豫输出、三空带导出与诊断输出。
两组共 76 项专项测试；没有执行无关模块测试。

源码变化限于上述三个工作流文件和版本声明，附带测试及说明。
不改变 C3/间距筛选门槛，不调用 VASP、不提交作业。版本与 ZIP 解压验证由
`scripts/verify_adsorption_registry_release.py` 完成。

发布包：`releases/surfacekit-linux-deploy-20261024-simatkit-v0.1.68.zip` 及同名 `.sha256`。
