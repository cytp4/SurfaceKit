@echo off
setlocal
chcp 65001 >nul
pushd "%~dp0" || exit /b 1
set "VIRTUAL_ENV="
set "PYTHONHOME="
set "PYTHONPATH="
set "PYTHONUTF8=1"
echo SurfaceKit - Keep this window open. First launch needs internet for Python 3.12 and packages.
"tools\windows-x64\uv.exe" run --no-config --no-project --python 3.12 -- python -IB launch.py "tools\windows-x64\uv.exe"
if errorlevel 1 (
  echo Startup failed. Check network, available space and the message above.
  pause
  popd
  exit /b 1
)
popd
