# SurfaceKit

表面物理研究工作台 · Studio 0.2.21 Beta 1

支持晶体构建与三维编辑、表面切割、吸附位点预览、研究分支、作业管理和结果分析。示例结构用于建模和流程演示，稳定性与收敛性需另行计算验证。

## 开发分工

在[十人代码分工与共享文件说明](docs/WORKFLOW_OWNERS.md)中查看每条工作流的源码、函数边界、分支示例与起步测试。[Excel 分工表](docs/SurfaceKit-Beta2.xlsx)列出验收任务。请用 Issue 认领具体改动，通过 Pull Request 复核。

## 下载组内试用包

请在 [0.2.21 Beta 1 发布页](https://github.com/cytp4/SurfaceKit/releases/tag/v0.2.21-beta.1) 选择 `SurfaceKit-0.2.21-Beta-1.zip`。完整解压后，Mac 双击 `Start.command`，Windows x64 双击 `Start.cmd`。首次需联网安装运行环境。阅读「先读我.txt」可试做 P/Ag(111) 模型。

Apple 芯片 Mac 已通过启动与浏览器验收。Windows x64 和 Intel Mac 完成启动文件与平台依赖核验，待实机反馈。组内转发请使用原始 ZIP，勿分享个人目录或登录链接。

## 从源码在 Mac 上运行

使用 Python 3.11 或更高版本，在仓库根目录执行以下命令。

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-web.txt
.venv/bin/python -m scripts.launch_studio_mac
```

浏览器会打开本机工作台。保留终端窗口，完成后按 Control + C 停止。环境建好后也可以双击「启动 SurfaceKit.command」。

## 开发与数据

- 前端源码在 `web/src` 和 `web/public`。仓库包含已构建的静态页面。前端改动后在 `web` 目录执行 `npm ci` 和 `npm run build`。
- [架构与验收](ARCHITECTURE.md) · [界面设计](DESIGN.md) · [更新记录](CHANGELOG.md)
- 本轮对应本地版本 `4883b4a`，沿用独立发布历史。保留示例、测试与网页源代码。历史诊断资料、个人工作目录、真实作业记录和本机运行环境单独保存，部分历史发布验证脚本需另备相应样例。
- 远程计算需自行配置服务器、调度器和获授权的计算软件及赝势。请勿提交私人配置、登录凭据、POTCAR 或科研数据。
