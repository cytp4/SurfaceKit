#!/bin/zsh
cd -- "${0:A:h}" || exit 1
for runtime in build/runtime/bin/python .venv/bin/python; do
  if [[ -x "$runtime" ]] && "$runtime" -c 'import uvicorn, asyncssh, fastapi' 2>/dev/null; then
    exec "$runtime" -m scripts.launch_studio_mac
  fi
done
echo '找不到 SurfaceKit 的 Python 环境。请查看「第一轮开发说明.md」。'
exit 1
