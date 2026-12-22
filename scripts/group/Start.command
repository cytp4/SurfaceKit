#!/bin/sh
set -eu
cd "$(dirname "$0")"
umask 077
case "$(uname -s)-$(uname -m)" in
    Darwin-arm64) uv=./tools/mac-arm64/uv ;;
    Darwin-x86_64) uv=./tools/mac-intel/uv ;;
    Linux-x86_64) uv=./tools/linux-x64/uv ;;
    *) echo '暂不支持当前系统架构。'; exit 1 ;;
esac
echo 'SurfaceKit 0.2.21 Beta 1 · 组内试用版'
if [ ! -x "$uv" ]; then
    echo '未找到可执行的启动工具，请用系统归档工具完整解压 ZIP 后重试。'
    exit 1
fi
echo '首次启动需联网获取 Python 3.12 和计算依赖。请保留此窗口。'
unset VIRTUAL_ENV PYTHONHOME PYTHONPATH
if "$uv" run --no-config --no-project --python 3.12 -- python -IB launch.py "$uv" "$@"; then
    exit 0
fi
echo '启动未完成。请检查网络、磁盘空间和上方报错，详见「先读我」。'
if [ -t 0 ]; then printf '按回车退出'; read -r _ || :; fi
exit 1
