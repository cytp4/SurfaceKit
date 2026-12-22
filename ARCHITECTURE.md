# 技术结构

浏览器先加载 web/src/entry.ts。默认进入 studio/Studio.tsx，带 ?classic 时加载原 main.tsx。两套界面按需加载，复用原有 FastAPI 会话。?classic=08 等参数指定经典版模块。生产静态目录由 Vite 生成。

- Studio.tsx 负责登录、首页与新建任务。?sample=slab、?sample=cup2 和 ?sample=cu 进入示例。?draft= 后接浏览器任务 ID。
- Workspace.tsx 管理工具、面板和选择。Crystal.tsx 使用 Three.js 向量和四元数做正交投影，由 Canvas 绘制。当前预览没有替换经典版 WEAS 编辑器。
- model.ts 提供任务索引和 POSCAR 导出。浏览器按任务 ID 分开保存记录与视图，键名前缀为 surfacekit.preview。该存储不含用户名、密码、令牌或服务器项目内容。
- scripts/build_studio_samples.py 通过 ASE 读取根目录两个 POSCAR，生成前后端共用的 surface_workflow/data/studio_samples.json。
- scripts/launch_studio_mac.py 保留环回端口，服务就绪后打开临时登录链接。窗口关闭后不会保留常驻后台服务。

## 0.2.1 项目存储

- studio/Research.tsx 使用已有 ServerSettings 和 RemoteDirectoryPicker。任务链接使用 ?space=<本机登记的工作目录 ID>&node=<研究节点 ID>。浏览器只为新项目记录目录偏好与跨标签刷新信号。离线工作区 ID 为 offline。
- /api/studio/{id} 复用认证、项目登记与 Executor。research.py 在目标目录所在机器执行读写，索引使用文件锁与原子替换。修改元数据时检查记录修订号，编辑器提交时检查来源路径和 SHA-256。并发冲突不会覆盖旧版本。
- 服务器目录内的 .surfacekit-web/research/index.json 索引关联 SurfaceKit/<id>/vNNNN-<随机标识>/POSCAR。新建、恢复和分支均生成独立副本。列表只包含元数据及最多 72 点的投影缩略图。编辑器按需读取单个结构到本机，保存时通过 research_save 写入新版本。视图仍由经典版的本机服务保存。
- /api/studio/{id}/from-draft 只接受指定离线任务和已保存版本，在本机验证来源再由 research_import 送到目标目录。默认离线目录为 .surfacekit-drafts。测试服务使用隔离的状态目录。
- 远端运行模块需包含 research.py 与 studio_samples.json。旧工作模块可以继续使用经典版。新界面单独报告 studio_version，经典版协议版本保持不变。

## 0.2.2 手动保存和参数快照

每个研究版本可附带 settings、guidance、operations、changes 和来源。索引保持兼容读取，旧版本不会被批量补写。research_parameters.py 负责检查参数、锁定与赝势。inspect 仅读取建议值，parameters 通过现有修订号和文件锁提交新的独立版本，annotate 只修改指定版本的文字说明。服务器桥接安装包需包含 research_parameters.py。前端入口为 studio/Parameters.tsx。新旧服务同时使用时，Mac 额外使用 localhost:8766 隔离 Cookie。

## 0.2.3 计算预览与结果回写

studio/VaspRuns.tsx 与 Threshold.tsx 通过 POST /api/studio/{id}/runs 调用 research_run。网关只允许离线使用 options、preview。运行环境打包 research_runs.py，沿用原有项目配置、VASP 输入生成、LSF 提交及结果读取。服务器须升级桥接模块。计算记录存放在 .surfacekit-web/research/runs/<任务编号>，输入包按算例分目录。准备时核对预览摘要，提交前核对文件摘要和资源，提交回执不明时不自动重试。应用结果时校验修订号、能量、结构与来源，追加研究版本。详见[第四轮开发说明](第四轮开发说明.md)。

## 0.2.4 体相工作流

studio/Bulk.tsx 提供晶胞比较和 EOS 曲线。研究任务通过已认证的 runs 接口使用 cell_info、cell_save 及 eos 扫描。research_bulk.py 复用 workflows/bulk.py 的晶胞分析、等比例缩放、固定网格和 Birch–Murnaghan 拟合。转换和拟合以输入版本为基准，服务端重新校验输出摘要和任务修订号。reference 保存单独静态计算的来源。运行环境需包含 research_bulk.py。Mac 启动器按 8765、8766、8767 顺序检查旧服务，新会话的 Cookie 名称按端口区分。

## 0.2.7 表面与吸附

studio/SurfaceLab.tsx 调用 model_preview、model_save。两者均可用于离线任务。research_models.py 调用原有表面、吸附及 symmetry2d 模块，处理结构生成、候选摘要、来源核验与结果换算。research_runs.py 对接 surface_static 和 models 扫描。每个算例独立写入 point-NN，复用文件摘要和提交保护。预览、保存和准备输入分别重建候选并校验摘要。运行环境打包 research_models.py。Mac 在旧服务占用前三个端口时可使用 8768。详见[第六至八轮开发说明](第六至八轮开发说明.md)。

## 0.2.10 对称性与多原子吸附

PatternLab.tsx 按研究任务、版本和模式在页面内保留临时表单。pattern_info、pattern_pool、pattern_save 通过已认证的 runs 接口处理。research_symmetry.py 调用 symmetry2d、workflows/symmetry.py 和 workflows/adsorption.py，分析与枚举不写用户目录。pattern_settings 跟随手动快照，使用来源 POSCAR 摘要判断是否可以恢复选定的轨道。生成的 patterns 构型复用 SurfaceLab.tsx 的保存、分支与输入预览。

research_runs.py 在 models 扫描中区分静态和吸附弛豫。case_branch 按原算例编号重新核验输入及收敛结果，生成独立子任务。远端运行包包含 research_symmetry.py。Mac 启动器在前四个端口存在旧版本时可使用 8769。详见[第九至十一轮开发说明](第九至十一轮开发说明.md)。

## 0.2.11 小团簇

research_cluster.py 生成几何与坐标，Cluster.tsx 根据候选的真实坐标绘制可旋转视图。cluster 和 supported 复用 model_preview 与 model_save。跨任务仅传递同一工作区的任务编号、版本号及摘要，保存前重新校验衬底和团簇文件。cluster_settings 保存建模选项。自由团簇使用 cluster_relax，组合结构使用 adsorption_relax。原有经典版生成器保持独立。运行包增加 research_cluster.py，Mac 兼容启动端口增加 8770。

## 0.2.12 作业管理

JobCenter.tsx 按需加载。入口为 `?jobs=1&space=目录编号`，可附加 task。返回计算记录通过 node、run、point 指定任务、算例和从零开始的测试点序号。Mac 兼容启动端口增加 8771。

`POST /api/studio/{id}/jobs` 经已有认证与 bridge 的 job_center 动作执行。job_center.py 读取研究索引和单次或批量算例元数据，按账号、作业号和绝对目录关联 LSF。列表只读有限的输出尾部，详情才解析力和最近 80 个能量点。终止操作核对提交回执、配置、选择摘要和实时状态，在写锁内先记录请求再调用调度器。重算和续算复用已有输入校验与版本快照，保存 recovery 来源，静态扫描点标记为 analysis_only。服务器工作模块需包含 job_center.py。

## 0.2.13 数据分析

入口为 `?analysis=1&space=目录编号`，可附带 task、run、point。AnalysisCenter.tsx 处理选择、筛选和来源，AnalysisChart.tsx 绘制 SVG，analysisData.ts 提供单位换算和 CSV 导出。Mac 启动器在旧端口被占用时可使用 8772。

`POST /api/studio/{id}/analysis` 经认证后分发到 analysis_center.py。catalog 使用作业目录摘要。compare 和 scan 接受已有 JobKey，在项目所在机器核验索引、摘要、调度状态和 VASP 输出，最多 24 个点。扫描必须按原序完整选择，复用 research_runs.convergence、research_models.analyze_series 与 research_bulk.fit_eos。接口不接受任意文件路径，不写项目或提交作业。离线模式只运行 analysis_samples.py 的内存示例。运行包包含两个分析模块。

## 0.2.14 材料库与结构输入

`?materials=1&space=目录编号` 支持 project 或 task 与 version 联合定位。Materials.tsx 管理来源、收藏和任务创建，MaterialView.tsx 只绘制预览。复用 Research.tsx 的文件选择器和经典版 MPKeyEditor。Mac 启动器在前面端口被旧工作台占用时可使用 8773。

认证接口 `POST /api/studio/{id}/materials` 在项目所在机器执行 materials.py。catalog、preview、search 只读。save、favorite 用独立索引锁保存个人条目，create 通过 research 的研究树写锁创建独立 V1。个人库位于 `.surfacekit-web/research/materials/<系统用户编号>/`。预览核对摘要包含来源、结构、参数和赝势信息，结构文件另存 SHA-256。服务器运行包包含 materials.py 和 materials_io 能力标记。离线工作区禁用在线检索和服务器目录。

## 0.2.15 表面热力学

`?analysis=phase&space=目录编号` 在数据分析中心打开 PhaseDiagram.tsx。经认证的分析接口支持 phase_catalog 与 phase，服务器通过 phase_analysis 分发，能力标记为 phase_io。旧服务器会提示更新工作模块。选择顺序为清洁表面、可选的纯元素体相、吸附候选。仅接受已有 JobKey，总数最多 24。离线仅通过 analysis_samples.py 提供内存示例。

analysis_center.py 复核计算版本、输入输出与收敛。phase_analysis.py 核对参考态、表面结构及计算条件。workflows/adsorption_phase.py 生成相对表面能直线，复用经典版 surface_energy_reporting.minimum_regions 求区间和并列点。计算无落盘副作用。浏览器切换化学势只对返回的直线求值。Mac 启动器可使用 8774 作为额外备用端口。

## 0.2.16 研究流程联动

StudyFlow.tsx 从任务打开现有计算工具。转入服务器复用 from-draft 接口，DraftTransfer 指定已有课题或新课题名。research.py 在工作目录锁内创建任务并保留已保存草稿的来源。bridge.py 的 flow_transfer、flow_catalog 区分新旧远端能力。Mac 启动器新增备用端口 8775。

analysis_center.py 的 catalog 可传 task_filter，由 job_center.py 限定记录范围。页面间通过目录、任务、输入版本、计算和测试点定位。VaspRuns.tsx 带入 ENCUT 前再次读取结果，手动保存时写入来源。research_runs.py 单独处理 adsorption_static 和 adsorption_point，避免将吸附能量作为清洁表面参考。

phase_catalog 可携带 PhaseContext。phase_analysis.py 沿版本 origin 查找结构摘要匹配的表面静态路径，再查找相关候选和课题内单质参考。预选仅返回记录标识，phase 仍重新核验实际输入和输出。tests/test_analysis_center.py 的 test_adsorption_branch_to_phase 覆盖从切面到相图的分支数据传递。

## 第十八轮服务器联调

Parameters.tsx 复用已有 kspacing 字段。服务端继续用 vasp.estimate_kmesh_for_structure 按倒格矢生成网格。config.py 支持可选的 scheduler.run_limit_minutes，vasp.write_lsf_script 将其写入新生成的脚本。research_runs.py 会在提交前拒绝与项目当前时限不一致的脚本。测试见 tests/test_core.py、tests/test_research_runs.py 和 scripts/verify_studio.py。

隔离验收命令不访问远端。实际服务器联调单独进行，个人目录及登录信息不写入项目源代码。

## 在这台 Mac 上重建和验收

在项目根目录执行。生成物由前端构建覆盖，请从 web/src 或 web/public 修改。

```sh
export PATH="$PWD/build/tools/node-v22.16.0-darwin-arm64/bin:$PATH"
(cd web && npm run build)
node --test tests/placement.test.mjs
build/runtime/bin/python -m scripts.verify_studio
TMPDIR=/private/tmp PYTHON_KEYRING_BACKEND=keyring.backends.null.Keyring build/runtime/bin/python -m scripts.verify_job_center
build/runtime/bin/python -m pytest -q tests/test_job_center.py
MPLCONFIGDIR="$PWD/build/test-mpl" build/runtime/bin/python -m pytest -q tests/test_analysis_center.py
MPLCONFIGDIR="$PWD/build/test-mpl" build/runtime/bin/python -m pytest -q tests/test_adsorption_phase.py tests/test_surface_energy_complete_reports.py tests/test_surface_energy_reporting.py tests/test_surface_thermodynamics.py tests/test_binary_surface_thermodynamics.py
MPLCONFIGDIR="$PWD/build/test-mpl" TMPDIR=/private/tmp PYTHON_KEYRING_BACKEND=keyring.backends.null.Keyring build/runtime/bin/python -m scripts.verify_analysis_center
MPLCONFIGDIR="$PWD/build/test-mpl" TMPDIR=/private/tmp PYTHON_KEYRING_BACKEND=keyring.backends.null.Keyring build/runtime/bin/python -m pytest -q tests/test_materials.py tests/test_web_mp.py
MPLCONFIGDIR="$PWD/build/test-mpl" TMPDIR=/private/tmp PYTHON_KEYRING_BACKEND=keyring.backends.null.Keyring build/runtime/bin/python -m scripts.verify_materials
MPLCONFIGDIR="$PWD/build/test-mpl" TMPDIR=/private/tmp PYTHON_KEYRING_BACKEND=keyring.backends.null.Keyring build/runtime/bin/python -m scripts.verify_study_flow
TMPDIR=/private/tmp PYTHON_KEYRING_BACKEND=keyring.backends.null.Keyring build/runtime/bin/python -m pytest -q tests/test_studio_bulk.py tests/test_bulk_archive.py tests/test_bulk_followup.py tests/test_web_bulk.py tests/test_web_jobs.py tests/test_research_runs.py tests/test_studio_research.py tests/test_research_parameters.py tests/test_structure_editor_model.py tests/test_structure_editor_display.py tests/test_structure_editor_web.py tests/test_web_runtime_recovery.py tests/test_studio_surface.py tests/test_studio_cluster.py tests/test_surface_symmetry_native.py tests/test_adsorption_registry_sd.py tests/test_surface_modified_sd.py
```

验收脚本使用临时数据目录、浏览器独立配置及随机环回端口。Chrome 截图写入 build/checks，退出时关闭测试服务。不会连接计算集群。

## 在其他电脑配置

组内成员使用 releases 目录的 SurfaceKit-0.2.21-Beta-1.zip，按包内说明启动。脚本位于 scripts/group，运行时数据存储在 ~/.surfacekit-group 或 Windows 的 %LOCALAPPDATA%/SurfaceKitGroup。桌面服务仅绑定 127.0.0.1:8790。首启使用 uv 和校验过的依赖，Intel Mac 单独解析版本。

维护者从项目根目录执行以下命令。打包前先构建网页，保留当前 web/node_modules 供生成第三方许可清单。build/group/uv 需要 uv 0.13.16 的四个 PyPI wheel 和上层目录的 uv.json 发布元数据。requirements.lock 和 intel.lock 在 build/group 下，由 uv pip compile 从 requirements-web.txt 生成，指定 Python 3.12、--only-binary :all:、--generate-hashes 和 --no-header。前者使用 --universal，后者指定 --python-platform x86_64-apple-darwin。原始锁定文件也保存在桌面 ZIP 中。

```sh
build/runtime/bin/python -m scripts.package_group
# 可选的 Linux 配套包还需要 build/round18/pinned.txt 和匹配的 wheels 目录
build/runtime/bin/python -m scripts.package_group --server
(cd releases && shasum -a 256 -c SurfaceKit-0.2.21-Beta-1.sha256)
```

依赖保持不变时，可执行 `python -m scripts.package_group --bootstrap /path/to/SurfaceKit-0.2.16-beta.zip`。该路径校验旧包和 npm 锁定文件的 SHA-256，仅复用指定的 uv 程序、第三方许可证和 Python 依赖锁。应用代码、启动脚本、说明和静态资源取自当前工作区。若依赖有变化，需按上文重新生成。桌面包不附带服务器离线环境。

跨平台依赖检查使用 `uv pip install --python-version 3.12 --python-platform x86_64-pc-windows-msvc --target build/cross-windows --only-binary :all: --require-hashes --strict -r requirements.lock`，在解压目录中运行。Intel Mac 使用 x86_64-apple-darwin、单独的目标目录及 intel.lock。该检查验证目标依赖的可用性和完整性，仍需分别在目标系统试用。

解压到新目录后可用 Start.command --check 加测试目录的绝对路径，显式指定自检虚拟环境位置。用 build/runtime/bin/python -m scripts.verify_group_release 解压后的应用目录 测试虚拟环境的Python路径 执行浏览器隔离验收。脚本核对包内文件摘要，使用临时用户目录和随机本机端口，不连接远程服务器。

### 开发环境

建议 Python 3.12、Node.js 22.16、Chrome。已有编译页面可以直接使用 Python 启动。平台相关细节见原开发交接指南。

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-dev.txt
(cd web && npm ci && npm run build)
.venv/bin/python -m surface_workflow.web
```


## 0.2.17 从零建模

StructureStart.tsx 收集单质晶格或完整晶胞，调用本机 /api/studio/build-crystal/preview。crystal_builder.py 只在内存生成 POSCAR，采用已有 materials 的 upload、preview、create 通道。应用在目标工作区复核来源和参数摘要，按需一次创建课题和任务。预览未写入研究记录，确认后 V1 保存完整 POSCAR、副本校验值、来源及初始参数。现有服务器材料库协议保持不变。

运行 build/runtime/bin/python -m pytest -q tests/test_crystal_builder.py 检查晶型、斜晶胞、坐标、重复位点和版本。组内包验收另覆盖首次建模、导入、历史重读。


## 0.2.18 独立结构工作台

入口为 /?structures=1&space=offline 或所选工作区。StructureDesk.tsx 复用 StructureStart 及 WEAS 编辑器。任务弹窗和材料库通过同源临时 BroadcastChannel 交接预览，URL 不含结构内容。材料来源由 materials 的 editor_copy 核对结构摘要，个人工作模块需要更新到本版。上传与从零构建的 POSCAR 由本机网关复制。
独立编辑会话与任务会话分别管理。工作台使用原导出器和材料库的预览摘要校验，禁止直接回写文件。修改已有材料或研究版本后保留适用设置与源结构摘要，移除原几何的计算引用。关闭工作台前需要手动导出或保存。

隔离验收使用 build/runtime/bin/python -m pytest -q tests/test_structure_desk.py 和 build/runtime/bin/python -m scripts.verify_structure_desk。组内 ZIP 解压验收包括独立编辑与任务弹窗转入。

## 0.2.19 晶格参考和 MP 检索

本机认证接口 GET /api/studio/lattice-references 读取 ase.data.reference_states，只选取能构建的晶型。HCP 根据表内 c/a 推算 c。crystal_builder.py 对声明采用参考值的请求重新校验元素、晶型和数值，来源标签包含 ASE 版本。自定义晶胞使用 vectors 或 parameters 二选一，后者由 ASE 生成右手晶格矢量。

MaterialView.tsx 仅对至多 256 个原子的工作台预览补画边界周期像，按原坐标索引联动。StructureDesk 与 Materials 共用 SearchMP。offline 表示本机草稿工作区，联网检索使用该工作区独立的 MP 凭据，服务器工作区沿用原项目凭据。密钥不随结构传递。

验收可运行 python -m pytest tests/test_crystal_builder.py tests/test_materials.py tests/test_structure_desk.py、python -m scripts.verify_structure_desk 和 python -m scripts.verify_materials。网页验收使用临时工作区和模拟的 Materials Project 响应。

## 0.2.20 独立工作台表面建模

DeskSurface.tsx 管理原输入、清洁基底和单个候选。materials 的 preview 通过 site_query 返回位点和结构摘要。Source.plan 携带原输入摘要、切面或减层设置、所选位点参数及目标摘要。desk_models.py 在工作区复用 research_models.generate 和 check_slab，进入编辑器、保存或创建任务时重建并校验结构。源结构、候选或约束发生变化时须重新预览。手动编辑后不沿用旧几何的能量。新版模块已纳入 runtime_install 的源码清单。

执行 python -m pytest tests/test_desk_models.py tests/test_studio_surface.py 和 python -m scripts.verify_desk_surface。浏览器在隔离工作区验证 Ag(111) 三层、切换单个 P 位点、生成独立任务及模拟服务器减层。

## 0.2.21 统一三维画布

StructureDesk.tsx 在 StructureStart 的画布位置挂载同源编辑器（desk=1、inline=1），仅在换结构时替换会话。父页面控制右栏和建模步骤，编辑器维护原子、选择、视角和撤销记录。消息校验来源窗口和源站，编辑状态按会话分发。DeskSurface 提供几何位点，editor-viewer.js 将编号投影到画布。保存与任务创建仍按当前修订号导出并校验。

独立工作台的体相边界由 editor_backend/display_geometry.py 的 faces 模式生成，至多 256 个输入原子时默认启用。边界像沿用源原子标识，不改坐标文件。运行 python -m pytest tests/test_structure_editor_display.py，以及 python -m scripts.verify_structure_desk、python -m scripts.verify_desk_surface、python -m scripts.verify_materials，分别覆盖边界几何、编辑切换与导出、吸附候选及材料库交接。
