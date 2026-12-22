#!/bin/sh
# Optional, only for a Linux account with no compatible SurfaceKit runtime.
set -eu
cd "$(dirname "$0")"
python="${1:-python3}"
"$python" -c 'import sys; assert sys.version_info >= (3,11), "Python 3.11+ required"'
base="$HOME/.local/share/surfacekit-web"
mkdir -p "$base/runtime"
folder=$(mktemp -d "$base/env-XXXXXXXX")
"$python" -m venv "$folder/venv"
cp -R surface_workflow ./*.py "$folder/"
"$folder/venv/bin/python" -m pip install -r requirements-web.txt
id=$("$python" -c 'import secrets; print(secrets.token_hex(8))')
runtime="$base/runtime/$id"
mkdir -m 700 "$runtime"
cat > "$folder/python" <<'EOF'
#!/bin/sh
here=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
export PYTHONPATH="$here${PYTHONPATH:+:$PYTHONPATH}"
exec "$here/venv/bin/python" "$@"
EOF
chmod 700 "$folder/python"
printf '%s\n' '{"root":"~","action":"capabilities"}' | "$folder/python" -B -m surface_workflow.web.bridge |
    "$python" -c 'import sys,json; assert json.load(sys.stdin)["ok"]'
"$python" -c 'import sys,shlex,pathlib; pathlib.Path(sys.argv[1]).write_text("#!/bin/sh\nexec "+shlex.quote(sys.argv[2])+" \"$@\"\n")' "$runtime/python" "$folder/python"
chmod 700 "$runtime/python"
printf 'SurfaceKit ready: %s\n' "$runtime/python"
