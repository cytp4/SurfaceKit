@echo off
setlocal EnableExtensions DisableDelayedExpansion
chcp 65001 >nul
pushd "%~dp0" || exit /b 1
set "VIRTUAL_ENV="
set "PYTHONHOME="
set "PYTHONPATH="
set "PYTHONUTF8=1"
echo SurfaceKit 0.2.21 Beta 1 - Windows x64
echo 请保留此窗口。首次启动需联网获取 Python 3.12 和依赖，稍后会自动打开浏览器。
if not exist "tools\windows-x64\uv.exe" (
  echo 找不到启动工具。请先完整解压 ZIP，再双击 Start.cmd。
  pause
  popd
  exit /b 1
)
"tools\windows-x64\uv.exe" run --no-config --no-project --python 3.12 -- python -IB launch.py "tools\windows-x64\uv.exe"
if errorlevel 1 (
  echo 启动未完成，请检查网络、磁盘空间和上方报错，详见「先读我」。
  pause
  popd
  exit /b 1
)
popd
exit /b 0
