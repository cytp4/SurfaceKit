# SurfaceKit

表面物理研究工作台 · Studio 0.2.21 预览版

支持晶体构建与三维编辑、表面切割、吸附位点预览、研究分支、作业管理和结果分析。示例结构用于建模和流程演示，稳定性与收敛性需另行计算验证。

## 在 Mac 上运行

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
- 源自本地版本 `ab33ac7` 的独立快照。保留示例、测试与网页源代码。历史诊断资料、个人工作目录、真实作业记录和本机运行环境单独保存，部分历史发布验证脚本需另备相应样例。
- 远程计算需自行配置服务器、调度器和获授权的计算软件及赝势。请勿提交私人配置、登录凭据、POTCAR 或科研数据。
