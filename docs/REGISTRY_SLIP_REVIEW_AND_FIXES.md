# SurfaceKit 04→04「Local surface registry slip from slab POSCAR」评审与改造建议

> 评审范围：`surface_workflow/workflows/surface_slip.py` 及其在
> `surface_workflow/interface/menu.py` 的 `generate_local_registry_slip` 入口。
> 目的：核对「当前 ChatGPT 生成的代码」是否满足以下既定需求，并给出**只改思路、不改代码**的改进建议。

## 0. 需求基线（用户确认）
1. 边界区域要**尽可能窄**（不做宽过渡带/多行 seam）。
2. 滑移区要是**完整、规则的形状**。
3. 生成结构要**整体保持 C3 对称**。
4. 对称中心要**自适应找最合适的**，不硬编码固定位置。

依据第 3 条（整体 C3），平行四边形（无 3 次旋转对称）不能作为 C3 模式的规则滑移区；
C3 模式规则区应限定为**三角形**与**正六边形**。平行四边形仅作为显式「非 C3/高级」模式保留。

---

## 1. 关键问题 P1：真实 slab 上窄边界无解（必须改）

### 现象
- 用六方晶胞 + 分数坐标构造真实 fcc(111)/hcp(0001) 板
  （`a_hex = 2.55/3.0/3.2 Å`，`lateral=6`，`size=6`），
  调用 `surface_c3_triangle_boundary_candidates(...)` 全部失败：

  ```
  No exact-C3 fast boundary template passed the short-contact and connector checks.
  minimum distance 1.472243 A is below 1.912500 A
  ```

- `surface_registry_boundary_candidates(construction_mode="boundary_ensemble")` 同样失败：
  `No compact ideal-patch boundary candidate passed the short-contact and gap checks.`
- `continuous_wall` 因小三角形 `selected depth=0 row(s)` 失败。

### 根因
1. 滑移矢量长度 = `d_NN / √3 ≈ 0.5774 · d_NN`（几何固有）。
2. `conflict_alpha`（默认 `0.75`，见 `DEFAULT_CONFLICT_ALPHA` L30）被**一值两用**：
   - ① 用于**确定 seam 删除集合**：位移后与未位移原子距离 `< conflict_alpha·d_NN` 的原子会被强制移除
     （`surface_c3_triangle_boundary_candidates` 中 `mandatory_original` / `mandatory_removed_orbits`）。
   - ② 用于**筛选最终结构全局最短距离**：`_fast_c3_candidate_metrics` L3642
     `minimum < conflict_alpha·d_NN` 即判失败。
3. 因此：
   - `alpha ≥ 0.58`：候选边界原子必然相距 `≈0.5774·d_NN`，永远低于 `0.75·d_NN` → 判短路失败；
   - `alpha < 0.577`：seam 判定失效 → 报
     `The slab cannot provide the explicitly requested 1 C3 seam row(s) while retaining ...`。
4. 本质矛盾：**「刚性整块平移满滑移 + 外部补连接原子」的窄缝模型**，边界原子必然落到 hollow 位
   （`0.5774·d_NN` 压缩），物理上与「同域 `0.75·d_NN` 短路下限」不可兼得。
5. 测试之所以通过，只是因为测试几何退化（见 P4）。

### 改进方案
1. **解耦两个阈值**：
   - seam 判定：用 `≈0.60–0.70 · d_NN` 识别「位移后与未位移原子冲突」以确定删除范围；
   - 最终验证：**按域区分**——同域核心（shifted core / unshifted core）仍严格 `0.75·d_NN`；
     跨域 seam 原子接受物理下限 `≈0.50–0.55·d_NN`（仅拒绝真正重叠，`<0.5·d_NN`）。
2. **seam 由「刚性满滑移 + 大外部缝」改为「窄分数位移 soliton」**：
   - 内部满滑移到位；
   - 边界 1–2 行原子处于滑移矢量的**中间分数位移**，使两侧距离合理，而非 `0.5774·d_NN` 满压缩；
   - 可复用已有 `_continuous_disregistry_weights` / `_profiled_disregistry_weights` /
     `_weighted_shift_structure`（L1058 / L1115 / L1210）。
3. **C3 保持**：整个 C3 轨道使用同一方向的分数位移权重，保证逐轨道 C3 一致；
   在 `_fast_c3_candidate_metrics` 继续用「映射残差 + 轨道闭合」断言整体 C3。
4. **验收**：真实 hex 分数坐标 fcc(111)/hcp(0001) 板上，
   `patch + triangle + c3_fast`（`c3_boundary_shell_rows=1`）须产出 ≥1 候选，
   且 `strict_c3_valid=True`、同域核心最短距离 `≥0.75·d_NN`。

---

## 2. 问题 P2：对称中心「自适应」不足

### 现象
- `surface_c3_triangle_boundary_candidates` 中
  `valid_center_trials.sort(key=lambda item: item[0])`（L4281），
  主键 `item[0] = (reference_distance, maximum_atomic_mapping_residual_A, label)`。
- 主键是 `reference_distance`（候选中心离用户所点 `center_atom` 的距离），
  其次才是映射残差。结果：**「离得近但边界乱」的中心会压过「稍远但更干净」的中心**。

### 改进方案
- 排序主键改为**边界质量 / 常识最优**，按优先级：
  1. `len(mandatory_removed_local)` 最小（需移除/重建原子最少 → seam 最窄最干净）；
  2. `triangle_shell_cutoff` 最小；
  3. `target_mapping_residual` 最小；
  4. `reference_distance` 仅作并列破平（尽量靠近用户关注区域）。
- `c3_center="auto"` 本就在 `atom / fcc_hollow / hcp_hollow` 三者中尝试，
  只需把「谁最优」从「亲近」改为「能形成完整三角且边界开销最小」。

---

## 3. 问题 P3：规则形状范围与 C3 冲突（需按「整体 C3」收缩）

### 现象
- 非三角形形状（parallelogram / hexagon）走
  `deterministic_fast` → `surface_deterministic_patch_candidates`（L5121）
  → 直接 `surface_slip(..., boundary_mode="preserve_shifted")`，
  即**刚性平移 + 删冲突原子**，`transition_width_rows=0`、`added_indices_1based=[]`，
  **无任何窄边界组装，也不保证 C3**。
- 菜单文案却写「patch [recommended]: triangle/parallelogram/hexagon …
  smallest outer boundary shell reconstructed」，与实际行为不符。
- 几何约束：平行四边形无 3 次旋转对称，**不能成为整体 C3 的规则滑移区**。

### 改进方案
1. **C3 模式只保留三角形与正六边形**；对平行四边形明确拒绝（`ValueError`），
   或仅在「高级 / 非 C3」模式保留并清晰标注。
2. **正六边形**支持 C3/C6，应升级为类似 `triangle_c3_fast` 的
   **C3 轨道窄边界组装**（而非 rigid+delete）：
   - 泛化 `regular_slip_region_points` / `_select_exact_c3_triangle_sites`，
     把「完整 shell / 行数 n..1 / 周长 3(n-1)」校验改成六边形的
     「完整六边形 shell / 周长 6(n-1)」等价校验；
   - 按 C3（或 C6）轨道做移除/新增/分数位移。
3. **更新菜单与文档**：明确「三角形/正六边形=整体 C3 窄边界组装；
   平行四边形不属于 C3 模式」。

---

## 4. 问题 P4：测试夹具退化，且 fcc=hcp（必须先改，否则无法验证）

### 现象
- `tests/test_surface_slip.py` 的 `make_close_packed_slab` 把
  `(2/3,1/3)`、`(1/3,2/3)` 当作 **Cartesian 坐标**传入 `Structure(...)`，
  而非六方晶胞分数坐标 → top 层原子挤在原点附近，靠 supercell 平铺才凑出 3.2 Å。
- 实测：`stacking="fcc"` 与 `"hcp"` 都返回 `registry=fcc-like`、
  `second=(0.6667,0.6667)`、`third=(0.3333,0.3333)`，且候选完全一致。
- 结论：**「fcc」与「hcp」测试实际是同一几何体跑两遍**，
  没有真正检验 HCP registry，也没有暴露 P1 的真实失败。

### 改进方案
- 改用六方晶胞 + 分数坐标堆垛：`A=(0,0), B=(2/3,1/3), C=(1/3,2/3)`，
  `fcc=ABCABC`、`hcp=ABABAB`。
- 新增断言：`fcc→fcc-like`、`hcp→hcp-like`。
- 让所有 fast-C3 / boundary-ensemble 回归都跑在真实几何体上，
  否则后续对阈值的任何「放宽」可能只是针对退化几何的调参。

---

## 5. 建议实现顺序
1. 先修 P4 测试夹具（真实几何），使 P1 的失败可稳定复现。
2. 修 P1：解耦 `conflict_alpha` + 引入「跨域物理下限 + 窄分数位移 soliton」，
   并加 C3 轨道一致性约束。
3. 修 P2：中心按边界质量排序自适应。
4. 修 P3：C3 模式限缩到三角形/正六边形，升级六边形为 C3 轨道窄边界，
   拒绝/隔离平行四边形，更新文案。

---

## 6. 验收标准
- 真实 hex 分数坐标 fcc(111)/hcp(0001) 板上：
  `patch + triangle + c3_fast`、`c3_boundary_shell_rows=1` 均能产出 ≥1 候选。
- 每个候选 `strict_c3_valid=True`；`single_candidate_has_c3=True`；
  C3 映射残差 `< 1e-6 Å`。
- 同域核心（shifted core / unshifted core）最短距离 `≥0.75·d_NN`；
  跨域 seam 不出现 `<0.5·d_NN` 的真空叠。
- 边界为窄缝（1–2 行），不存在多行宽过渡带。
- 对称中心由边界质量自适应选出（非仅离 `center_atom` 最近）。
- 菜单/文档与「三角形/正六边形=整体 C3；平行四边形=非 C3 高级模式」一致。
- 测试通过 `make_close_packed_slab` 修复后的真实几何回归，
  且 `fcc→fcc-like`、`hcp→hcp-like` 断言成立。

---

## 7. 已复核的代码位置（供定位）
- 短路阈值默认值：`DEFAULT_CONFLICT_ALPHA = 0.75`（`surface_slip.py` L30）。
- 全局最短距离筛：`_fast_c3_candidate_metrics`（L3613，含 L3642 检查）；
  `_fast_c3_coordinate_screen`（L3910，含 L3865 检查）。
- 紧凑边界筛：`_compact_patch_boundary_ensemble`（L2337，含 L2488/L2676）。
- 中心排序：`surface_c3_triangle_boundary_candidates`（L4107，`valid_center_trials.sort` L4281）。
- 非三角形刚性模式：`surface_deterministic_patch_candidates`（L5121）。
- 测试夹具：`tests/test_surface_slip.py` 的 `make_close_packed_slab`（约 L24）。
- 连续/分数位移相关复用点：`_continuous_disregistry_weights`（L1058）、
  `_profiled_disregistry_weights`（L1115）、`_weighted_shift_structure`（L1210）。
