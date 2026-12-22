# SurfaceKit 十人代码分工

适用版本为 0.2.21 Beta 1，目标为 Beta 2。编号与[工作流分工表](SurfaceKit-Beta2.xlsx)一致。先按工作流定位文件，再查[共享代码边界](#共享代码边界)。同一个文件出现多次时，按函数或业务分支分工。

| 编号 | 主责工作流 | GitHub 账号 | 建议复核编号 |
|---|---|---|---|
| 01 | [结构工作台与材料库](#01-结构工作台与材料库) | 待认领 | 03、07 |
| 02 | [体相与参数收敛](#02-体相与参数收敛) | 待认领 | 03、08 |
| 03 | [表面研究](#03-表面研究) | 待认领 | 01、04 |
| 04 | [吸附研究](#04-吸附研究) | 待认领 | 03、05 |
| 05 | [对称性研究](#05-对称性研究) | 待认领 | 04 |
| 06 | [团簇研究](#06-团簇研究) | 待认领 | 03、04 |
| 07 | [研究流程与版本](#07-研究流程与版本) | 待认领 | 01、08 |
| 08 | [作业管理与调度](#08-作业管理与调度) | 待认领 | 02、10 |
| 09 | [数据分析与相图](#09-数据分析与相图) | 待认领 | 04、03 |
| 10 | [安装与服务器连接](#10-安装与服务器连接) | 待认领 | 07、08 |

## 认领与提交

上表记录长期负责人，Issue 记录每项任务的认领和进度。建议 07 统一维护 Excel 汇总表，其他成员在 Issue 中更新，避免多人合并同一份二进制表格。测试同学只需领取试用包。参与开发的同学使用自己的 GitHub 账号，在获得仓库访问权限后从 GitHub 克隆源码。

```sh
git clone https://github.com/cytp4/SurfaceKit.git
cd SurfaceKit
```

1. 向项目负责人提供 GitHub 用户名，由一人集中更新上表。每项改动单开一个 Issue，标题带分工表任务号，例如 `[04-1] 切换 P 位点时保留吸附高度`。Issue 写明涉及的文件、函数、复现输入和预期结果。
2. 从最新 main 建短分支。以下命令以 04 为例，在自己的仓库副本根目录执行。分支名按任务更换，避免多人共用同一分支。

```sh
git switch main
git pull --ff-only origin main
git switch -c codex/04-site-clearance
```

3. 先运行该工作流的起步测试，再修改代码，并给本次改动增加回归用例。需要 Python 依赖时，在独立环境执行 `python -m pip install -r requirements-dev.txt`。涉及浏览器的脚本需要 Chrome 和对应环境，请先核对脚本的测试范围。
4. 只暂存与任务相关的文件。示例仅适用于改动了这两个文件的情况。

```sh
git add -- surface_workflow/web/research_models.py tests/test_studio_surface.py
git diff --cached
git commit -m "[04-1] 核对切换位点时的吸附高度"
git push -u origin codex/04-site-clearance
```

5. 在 GitHub 创建指向 main 的 Pull Request（PR，合并请求），关联 Issue 并请相邻工作流复核。评审通过后合并，再关闭对应问题。共享文件先在 Issue 约定具体函数，后合入的分支先同步 main 并重跑相关测试。上述分工为组内约定，尚未启用自动指派或强制审批。
6. 提交验证材料时用最小可复现输入和脱敏日志。不要提交个人账号、令牌、密钥、POTCAR、私人结构和真实作业目录。测试优先离线或模拟，真实作业另行确认权限和机时。

## 共同约定

- 网页开发改 `web/src` 或 `web/public`。前端开发者可在 `web` 下执行 `npm ci` 和 `npm run build` 自检，仅暂存本次源文件。构建会覆盖 `surface_workflow/web/static/`，请先确认目录内没有需要保留的手动修改。建议 07 在发布前统一重建并单独提交产物，10 用该提交打包。
- 应用层由 `surface_workflow/web/` 组织，科研计算优先在 `surface_workflow/workflows/` 及对应算法模块维护。新增远程依赖由 10 核对打包清单。影响源文件、参数继承或结果可比性时请 07 与 09 一起核对。
- 用同一份 Ag 常规胞做交接。构建 Ag(111) 三层、2×2、底层固定、真空 12 Å，检查 12 个 Ag 和 4 个固定标记。再放 1 个 P，换位点仍为 13 个原子。另开分支后确认原结构及旧参数版本不变。这个例子用于检查流程，不能替代收敛测试。

## 共享代码边界

| 仓库文件 | 协调人 | 具体归属 | 合并前核对 |
|---|---|---|---|
| [`web/src/studio/DeskSurface.tsx`](../web/src/studio/DeskSurface.tsx) | 03 | 03 负责 useDeskSurface 内的 cut 和减层。04 负责 query、search、choose 及 site。01 负责外层画布。 | 调整工具切换或预览状态，请 01、03、04 试一次切面、选位点和返回建模。 |
| [`surface_workflow/web/desk_models.py`](../surface_workflow/web/desk_models.py) | 03 | 03 管 Cut、_trim 和 derive 的 cut、keep。04 管 SiteQuery、candidates 和 derive 的 site。 | 修改 DeskPlan、来源摘要或结构识别后，由 01、03、04 核对旧结构重新打开。 |
| [`web/src/studio/SurfaceLab.tsx`](../web/src/studio/SurfaceLab.tsx) | 03 | 03 管 slab、layers、vacuum。04 管 sites。06 管 cluster、supported。05 和 04 核对 patterns。 | 03 维护共用的 specification、perform 和布局。涉及公共字段时，相关分支各保留一个回归案例。 |
| [`surface_workflow/web/research_models.py`](../surface_workflow/web/research_models.py) | 03 | 03 管 _slabs、_gaps、surface_energy。04 管 _sites、_decorate。05 管 _symmetry。06 管团簇分派。 | 03 维护 ModelSpec 与 generate 分派。save_models 涉及版本时请 07 复核，新增算法放入各自模块。 |
| [`web/src/studio/PatternLab.tsx`](../web/src/studio/PatternLab.tsx) | 05 | 04 管 direct 自由吸附与 transferSite。05 管对称约束、候选轨道和枚举。 | recipe、changeDirection 由 05 协调。04 与 05 双向切换并核对元素、距离和约束。 |
| [`web/src/studio/Parameters.tsx`](../web/src/studio/Parameters.tsx) | 02 | 02 管 Parameters 参数表单和参数来源。07 管 ResearchHistory、eventName、versionName。 | 锁定、默认值、历史显示变化同时检查旧版本与新分支。由 02 和 07 复核。 |
| [`web/src/studio/VaspRuns.tsx`](../web/src/studio/VaspRuns.tsx) | 08 | 02 管 fields 的扫描设置及 useCutoff。08 管 run、confirm、输入预览和回执。 | branchResult 由 08 和 07 核对。对照单作业、部分失败批次与重复点击。 |
| [`surface_workflow/web/research_runs.py`](../surface_workflow/web/research_runs.py) | 08 | 02 管 convergence 和 _package 的扫描参数。08 管 _check_inputs、_submission 和作业状态。 | 改 _model_package 请对应科学流程复核。改 _result 请 09 核对，改 _relaxed_branch 请 07 核对。 |
| [`web/src/studio/Research.tsx`](../web/src/studio/Research.tsx) | 07 | 07 管 Manager、Task、任务切换和组件装配。业务负责人在自己的子组件里实现功能。 | 变更入口、通用属性或任务类型时，同步检查 model.ts、StudyFlow.tsx 与工作台返回路径。 |
| [`surface_workflow/web/research.py`](../surface_workflow/web/research.py) | 07 | 07 管 _snapshot、_change、_commit、read_draft。02 提供参数快照，其他人提供结构与来源字段。 | 改存储格式要覆盖旧版读取、保存副本、分支继承和旧能量失效。 |
| [`surface_workflow/web/app.py`](../surface_workflow/web/app.py) | 10 | 10 管 create_app 和连接接口。01 对应 studio_materials，07 对应 studio，08 对应 studio_jobs、studio_runs，09 对应 studio_analysis。 | 接口负责人先约定字段，10 复核本地和远程请求。业务逻辑放在对应模块。 |
| [`surface_workflow/web/bridge.py`](../surface_workflow/web/bridge.py) | 10 | 10 管 dispatch 的远端分派。各工作流负责对应请求及返回结构。 | 新增远端模块同时检查 runtime_install.py 的 source_bundle，核对本地和远端导入。 |
| [`tests/test_studio_surface.py`](../tests/test_studio_surface.py) | 03 | 03 管 test_layer_convergence。04 管 test_coadsorption_and_comparable_inputs。05 管 test_symmetry 及子群用例。 | 跨流程用例共同复核。新增独立场景可单独建测试文件，保留原有断言。 |
| [`tests/test_research_runs.py`](../tests/test_research_runs.py) | 08 | 02 管 test_mesh_scan 和 test_scan_threshold_and_incomplete_results。08 管防重投、断线和回执。 | 扫描阈值与提交逻辑相互独立。用模拟队列验证，不能向真实集群自动发作业。 |
| [`surface_workflow/web/static/`](../surface_workflow/web/static/) | 07 | 这是 Vite 生成的输出目录。01 至 10 修改 web/src 或 web/public 中的源码。 | 建议 07 合并前端改动后集中构建并单独提交产物，10 用同一提交打包和测试。不要手工改带哈希的文件。 |

## 01 结构工作台与材料库

核对 POSCAR 导入、编辑、导出后坐标和固定标记。建模页只消费 03 的切面和 04 的位点结果。

- **界面**　[`web/src/studio/StructureDesk.tsx`](../web/src/studio/StructureDesk.tsx)、[`web/src/studio/StructureStart.tsx`](../web/src/studio/StructureStart.tsx)、[`web/src/studio/Materials.tsx`](../web/src/studio/Materials.tsx)、[`web/src/studio/MaterialView.tsx`](../web/src/studio/MaterialView.tsx)、[`web/src/studio/deskTransfer.ts`](../web/src/studio/deskTransfer.ts)、[`web/src/studio/structureDesk.css`](../web/src/studio/structureDesk.css)、[`web/src/studio/structureStart.css`](../web/src/studio/structureStart.css)、[`web/src/studio/materials.css`](../web/src/studio/materials.css)
- **接口和模型**　[`surface_workflow/web/crystal_builder.py`](../surface_workflow/web/crystal_builder.py)、[`surface_workflow/web/materials.py`](../surface_workflow/web/materials.py)、[`surface_workflow/web/structure_editor.py`](../surface_workflow/web/structure_editor.py)、[`surface_workflow/web/editor_backend/`](../surface_workflow/web/editor_backend/)
- **计算方法**　[`surface_workflow/workflows/mp.py`](../surface_workflow/workflows/mp.py)
- **相关入口**　[`web/public/structure-editor/`](../web/public/structure-editor/)、[`web/src/MPParameters.tsx`](../web/src/MPParameters.tsx)
- **回归测试**　[`tests/test_structure_desk.py`](../tests/test_structure_desk.py)、[`tests/test_crystal_builder.py`](../tests/test_crystal_builder.py)、[`tests/test_materials.py`](../tests/test_materials.py)、[`tests/test_structure_editor_model.py`](../tests/test_structure_editor_model.py)、[`tests/test_structure_editor_display.py`](../tests/test_structure_editor_display.py)、[`tests/test_structure_editor_web.py`](../tests/test_structure_editor_web.py)
- **联调脚本**　[`scripts/verify_structure_desk.py`](../scripts/verify_structure_desk.py)、[`scripts/verify_materials.py`](../scripts/verify_materials.py)
- **建议复核**　03、07
- **分支示例**　`codex/01-poscar-roundtrip`
- **起步测试**　`python -m pytest -q tests/test_structure_desk.py tests/test_crystal_builder.py`


## 02 体相与参数收敛

核对 ENCUT、K 网格、EOS 和体相参考。只改收敛判据与扫描设置，实际提交由 08 负责。

- **界面**　[`web/src/studio/Bulk.tsx`](../web/src/studio/Bulk.tsx)、[`web/src/studio/Parameters.tsx`](../web/src/studio/Parameters.tsx)、[`web/src/studio/Threshold.tsx`](../web/src/studio/Threshold.tsx)、[`web/src/studio/bulk.css`](../web/src/studio/bulk.css)、[`web/src/studio/parameters.css`](../web/src/studio/parameters.css)
- **接口和模型**　[`surface_workflow/web/research_bulk.py`](../surface_workflow/web/research_bulk.py)、[`surface_workflow/web/research_parameters.py`](../surface_workflow/web/research_parameters.py)
- **计算方法**　[`surface_workflow/workflows/bulk.py`](../surface_workflow/workflows/bulk.py)、[`surface_workflow/workflows/bulk_archive.py`](../surface_workflow/workflows/bulk_archive.py)、[`surface_workflow/workflows/bulk_followup.py`](../surface_workflow/workflows/bulk_followup.py)
- **相关入口**　[`web/src/BulkParameters.tsx`](../web/src/BulkParameters.tsx)
- **回归测试**　[`tests/test_studio_bulk.py`](../tests/test_studio_bulk.py)、[`tests/test_research_parameters.py`](../tests/test_research_parameters.py)、[`tests/test_bulk_followup.py`](../tests/test_bulk_followup.py)
- **建议复核**　03、08
- **分支示例**　`codex/02-kmesh-source`
- **起步测试**　`python -m pytest -q tests/test_studio_bulk.py tests/test_research_parameters.py`


## 03 表面研究

核对两处切面、层数、约束和净真空。维护清洁基底与表面能，位点交给 04。

- **界面**　[`web/src/studio/DeskSurface.tsx`](../web/src/studio/DeskSurface.tsx)、[`web/src/studio/SurfaceLab.tsx`](../web/src/studio/SurfaceLab.tsx)、[`web/src/studio/surfaceLab.css`](../web/src/studio/surfaceLab.css)
- **接口和模型**　[`surface_workflow/web/desk_models.py`](../surface_workflow/web/desk_models.py)、[`surface_workflow/web/research_models.py`](../surface_workflow/web/research_models.py)
- **计算方法**　[`surface_workflow/workflows/surface.py`](../surface_workflow/workflows/surface.py)、[`surface_workflow/workflows/slab_convergence.py`](../surface_workflow/workflows/slab_convergence.py)、[`surface_workflow/workflows/surface_thermodynamics.py`](../surface_workflow/workflows/surface_thermodynamics.py)、[`surface_workflow/workflows/surface_energy_reporting.py`](../surface_workflow/workflows/surface_energy_reporting.py)
- **相关入口**　[`web/src/SurfaceParameters.tsx`](../web/src/SurfaceParameters.tsx)、[`web/src/SurfaceConvergence.tsx`](../web/src/SurfaceConvergence.tsx)
- **回归测试**　[`tests/test_desk_models.py`](../tests/test_desk_models.py)、[`tests/test_studio_surface.py`](../tests/test_studio_surface.py)、[`tests/test_surface_thermodynamics.py`](../tests/test_surface_thermodynamics.py)
- **联调脚本**　[`scripts/verify_desk_surface.py`](../scripts/verify_desk_surface.py)
- **建议复核**　01、04
- **分支示例**　`codex/03-slab-layers`
- **起步测试**　`python -m pytest -q tests/test_desk_models.py tests/test_studio_surface.py`


## 04 吸附研究

负责吸附位点、碰撞与自由共吸附。使用 05 的等价分类，把构型和基底版本交给 09。

- **界面**　[`web/src/studio/DeskSurface.tsx`](../web/src/studio/DeskSurface.tsx)、[`web/src/studio/SurfaceLab.tsx`](../web/src/studio/SurfaceLab.tsx)、[`web/src/studio/PatternLab.tsx`](../web/src/studio/PatternLab.tsx)
- **接口和模型**　[`surface_workflow/web/desk_models.py`](../surface_workflow/web/desk_models.py)、[`surface_workflow/web/research_models.py`](../surface_workflow/web/research_models.py)、[`surface_workflow/web/adsorption_models.py`](../surface_workflow/web/adsorption_models.py)、[`surface_workflow/web/adsorption_review.py`](../surface_workflow/web/adsorption_review.py)
- **计算方法**　[`surface_workflow/workflows/adsorption.py`](../surface_workflow/workflows/adsorption.py)、[`surface_workflow/workflows/adsorption_boundary_batch.py`](../surface_workflow/workflows/adsorption_boundary_batch.py)
- **相关入口**　[`web/src/AdsorptionModels.tsx`](../web/src/AdsorptionModels.tsx)
- **回归测试**　[`tests/test_studio_surface.py`](../tests/test_studio_surface.py)、[`tests/test_desk_models.py`](../tests/test_desk_models.py)、[`tests/test_web_adsorption_models.py`](../tests/test_web_adsorption_models.py)、[`tests/test_adsorption_registry_sd.py`](../tests/test_adsorption_registry_sd.py)
- **联调脚本**　[`scripts/verify_desk_surface.py`](../scripts/verify_desk_surface.py)
- **建议复核**　03、05
- **分支示例**　`codex/04-site-clearance`
- **起步测试**　`python -m pytest -q tests/test_studio_surface.py tests/test_desk_models.py`


## 05 对称性研究

维护平面群、轨道和去重规则。与 04 共用构型配方，核对切换约束时的元素和间距。

- **界面**　[`web/src/studio/PatternLab.tsx`](../web/src/studio/PatternLab.tsx)、[`web/src/studio/patterns.css`](../web/src/studio/patterns.css)
- **接口和模型**　[`surface_workflow/web/research_symmetry.py`](../surface_workflow/web/research_symmetry.py)、[`surface_workflow/web/research_models.py`](../surface_workflow/web/research_models.py)
- **计算方法**　[`surface_workflow/workflows/symmetry.py`](../surface_workflow/workflows/symmetry.py)
- **相关入口**　[`surface_workflow/symmetry2d.py`](../surface_workflow/symmetry2d.py)、[`web/src/SymmetryDiagram.tsx`](../web/src/SymmetryDiagram.tsx)、[`web/src/asuGeometry.ts`](../web/src/asuGeometry.ts)
- **回归测试**　[`tests/test_surface_symmetry_native.py`](../tests/test_surface_symmetry_native.py)、[`tests/test_studio_surface.py`](../tests/test_studio_surface.py)
- **建议复核**　04
- **分支示例**　`codex/05-orbit-dedup`
- **起步测试**　`python -m pytest -q tests/test_surface_symmetry_native.py tests/test_studio_surface.py`


## 06 团簇研究

维护自由和负载团簇的构型、旋转与放置。复用清洁表面，保留基底冻结标记。

- **界面**　[`web/src/studio/Cluster.tsx`](../web/src/studio/Cluster.tsx)、[`web/src/studio/SurfaceLab.tsx`](../web/src/studio/SurfaceLab.tsx)
- **接口和模型**　[`surface_workflow/web/research_cluster.py`](../surface_workflow/web/research_cluster.py)、[`surface_workflow/web/research_models.py`](../surface_workflow/web/research_models.py)
- **计算方法**　[`surface_workflow/workflows/cluster.py`](../surface_workflow/workflows/cluster.py)
- **相关入口**　[`clusters_generic.py`](../clusters_generic.py)
- **回归测试**　[`tests/test_studio_cluster.py`](../tests/test_studio_cluster.py)
- **建议复核**　03、04
- **分支示例**　`codex/06-cluster-height`
- **起步测试**　`python -m pytest -q tests/test_studio_cluster.py`


## 07 研究流程与版本

维护任务路由、手动保存、版本继承和分支。协调共享字段变更，并在发布前统一构建网页。

- **界面**　[`web/src/studio/Research.tsx`](../web/src/studio/Research.tsx)、[`web/src/studio/StudyFlow.tsx`](../web/src/studio/StudyFlow.tsx)、[`web/src/studio/Studio.tsx`](../web/src/studio/Studio.tsx)、[`web/src/studio/Workspace.tsx`](../web/src/studio/Workspace.tsx)、[`web/src/studio/model.ts`](../web/src/studio/model.ts)、[`web/src/studio/Shared.tsx`](../web/src/studio/Shared.tsx)、[`web/src/studio/research.css`](../web/src/studio/research.css)、[`web/src/studio/studyFlow.css`](../web/src/studio/studyFlow.css)、[`web/src/studio/studio.css`](../web/src/studio/studio.css)
- **接口和模型**　[`surface_workflow/web/research.py`](../surface_workflow/web/research.py)
- **相关入口**　[`web/src/entry.ts`](../web/src/entry.ts)
- **回归测试**　[`tests/test_studio_research.py`](../tests/test_studio_research.py)、[`tests/test_research_parameters.py`](../tests/test_research_parameters.py)
- **联调脚本**　[`scripts/verify_study_flow.py`](../scripts/verify_study_flow.py)、[`scripts/verify_studio.py`](../scripts/verify_studio.py)
- **建议复核**　01、08
- **分支示例**　`codex/07-branch-history`
- **起步测试**　`python -m pytest -q tests/test_studio_research.py tests/test_research_parameters.py`


## 08 作业管理与调度

维护 LSF 提交、回执、重试和续算。核对扫描点与作业号，不修改收敛物理判据。

- **界面**　[`web/src/studio/JobCenter.tsx`](../web/src/studio/JobCenter.tsx)、[`web/src/studio/VaspRuns.tsx`](../web/src/studio/VaspRuns.tsx)、[`web/src/studio/jobCenter.css`](../web/src/studio/jobCenter.css)、[`web/src/studio/runs.css`](../web/src/studio/runs.css)
- **接口和模型**　[`surface_workflow/web/job_center.py`](../surface_workflow/web/job_center.py)、[`surface_workflow/web/research_runs.py`](../surface_workflow/web/research_runs.py)、[`surface_workflow/web/jobs.py`](../surface_workflow/web/jobs.py)、[`surface_workflow/web/node_availability.py`](../surface_workflow/web/node_availability.py)
- **计算方法**　[`surface_workflow/workflows/jobs.py`](../surface_workflow/workflows/jobs.py)
- **相关入口**　[`web/src/RemoteJobs.tsx`](../web/src/RemoteJobs.tsx)、[`web/src/LSFResourceFields.tsx`](../web/src/LSFResourceFields.tsx)
- **回归测试**　[`tests/test_job_center.py`](../tests/test_job_center.py)、[`tests/test_research_runs.py`](../tests/test_research_runs.py)、[`tests/test_web_jobs.py`](../tests/test_web_jobs.py)、[`tests/test_web_node_availability.py`](../tests/test_web_node_availability.py)
- **联调脚本**　[`scripts/verify_job_center.py`](../scripts/verify_job_center.py)
- **建议复核**　02、10
- **分支示例**　`codex/08-receipt-check`
- **起步测试**　`python -m pytest -q tests/test_job_center.py tests/test_research_runs.py`


## 09 数据分析与相图

负责跨版本比较、能量归一化、相图和导出。复用 03 的表面能与 04 的来源记录。

- **界面**　[`web/src/studio/AnalysisCenter.tsx`](../web/src/studio/AnalysisCenter.tsx)、[`web/src/studio/AnalysisChart.tsx`](../web/src/studio/AnalysisChart.tsx)、[`web/src/studio/analysisData.ts`](../web/src/studio/analysisData.ts)、[`web/src/studio/PhaseDiagram.tsx`](../web/src/studio/PhaseDiagram.tsx)、[`web/src/studio/analysisCenter.css`](../web/src/studio/analysisCenter.css)、[`web/src/studio/phase.css`](../web/src/studio/phase.css)
- **接口和模型**　[`surface_workflow/web/analysis_center.py`](../surface_workflow/web/analysis_center.py)、[`surface_workflow/web/analysis_samples.py`](../surface_workflow/web/analysis_samples.py)、[`surface_workflow/web/phase_analysis.py`](../surface_workflow/web/phase_analysis.py)
- **计算方法**　[`surface_workflow/workflows/adsorption_phase.py`](../surface_workflow/workflows/adsorption_phase.py)、[`surface_workflow/workflows/binary_surface_thermodynamics.py`](../surface_workflow/workflows/binary_surface_thermodynamics.py)、[`surface_workflow/workflows/results.py`](../surface_workflow/workflows/results.py)
- **回归测试**　[`tests/test_analysis_center.py`](../tests/test_analysis_center.py)、[`tests/test_adsorption_phase.py`](../tests/test_adsorption_phase.py)、[`tests/test_binary_surface_thermodynamics.py`](../tests/test_binary_surface_thermodynamics.py)
- **联调脚本**　[`scripts/verify_analysis_center.py`](../scripts/verify_analysis_center.py)
- **建议复核**　04、03
- **分支示例**　`codex/09-energy-reference`
- **起步测试**　`python -m pytest -q tests/test_analysis_center.py tests/test_adsorption_phase.py`


## 10 安装与服务器连接

维护启动器、SSH、远程模块清单和环境诊断。应用接口随对应业务复核，禁止打包个人目录。

- **接口和模型**　[`surface_workflow/web/remote.py`](../surface_workflow/web/remote.py)、[`surface_workflow/web/runtime_install.py`](../surface_workflow/web/runtime_install.py)、[`surface_workflow/web/bridge.py`](../surface_workflow/web/bridge.py)、[`surface_workflow/web/app.py`](../surface_workflow/web/app.py)、[`surface_workflow/web/storage.py`](../surface_workflow/web/storage.py)、[`surface_workflow/web/sftp_browser.py`](../surface_workflow/web/sftp_browser.py)
- **相关入口**　[`web/src/ServerSettings.tsx`](../web/src/ServerSettings.tsx)、[`web/src/RuntimeDetails.tsx`](../web/src/RuntimeDetails.tsx)、[`web/src/RemoteDirectoryPicker.tsx`](../web/src/RemoteDirectoryPicker.tsx)、[`scripts/group/`](../scripts/group/)、[`scripts/package_group.py`](../scripts/package_group.py)、[`scripts/launch_studio_mac.py`](../scripts/launch_studio_mac.py)
- **回归测试**　[`tests/test_web_runtime_recovery.py`](../tests/test_web_runtime_recovery.py)、[`tests/test_web_desktop.py`](../tests/test_web_desktop.py)
- **联调脚本**　[`scripts/verify_group_release.py`](../scripts/verify_group_release.py)
- **建议复核**　07、08
- **分支示例**　`codex/10-mac-startup`
- **起步测试**　`python -m pytest -q tests/test_web_runtime_recovery.py tests/test_web_desktop.py`
