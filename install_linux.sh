#!/usr/bin/env bash
set -euo pipefail

SURFACEKIT_VENV="${SURFACEKIT_VENV:-.venv}"
SURFACEKIT_INSTALL_DEPS="${SURFACEKIT_INSTALL_DEPS:-missing}"
SURFACEKIT_UPGRADE_PIP="${SURFACEKIT_UPGRADE_PIP:-auto}"
SIMATKIT_VERSION="$(tr -d '[:space:]' < VERSION 2>/dev/null || printf 'unknown')"

USE_SYSTEM_SITE_WAS_SET=0
if [ "${SURFACEKIT_USE_SYSTEM_SITE_PACKAGES+x}" = "x" ]; then
  USE_SYSTEM_SITE_WAS_SET=1
fi

is_interactive() {
  [ -t 0 ] && [ -t 1 ]
}

normalize_bool() {
  case "${1,,}" in
    1|yes|y|true|on) echo "1" ;;
    0|no|n|false|off) echo "0" ;;
    *)
      echo "[ERROR] Expected yes/no style value, got: $1" >&2
      return 1
      ;;
  esac
}

ask_yes_no() {
  local prompt="$1"
  local default_value="${2:-yes}"
  local reply
  local suffix

  if [ "$(normalize_bool "$default_value")" = "1" ]; then
    suffix="yes/no [yes]"
  else
    suffix="yes/no [no]"
  fi

  if ! is_interactive; then
    echo "[INFO] Non-interactive install: $prompt $suffix -> $default_value"
    [ "$(normalize_bool "$default_value")" = "1" ]
    return
  fi

  while true; do
    read -r -p "$prompt $suffix: " reply
    reply="${reply:-$default_value}"
    case "${reply,,}" in
      1|yes|y|true|on) return 0 ;;
      0|no|n|false|off) return 1 ;;
      *) echo "Please enter yes or no." ;;
    esac
  done
}

run_with_retry() {
  local description="$1"
  shift
  if "$@"; then
    return 0
  fi
  echo "[ERROR] $description failed." >&2
  echo "[INFO] If your server needs a pip mirror, set PIP_INDEX_URL and rerun." >&2
  if is_interactive && ask_yes_no "Retry this pip command now?" "yes"; then
    "$@"
    return
  fi
  return 1
}

python_meets_minimum() {
  "$1" -c 'import sys; raise SystemExit(0 if sys.version_info >= (3, 11) else 1)' >/dev/null 2>&1
}

if [ -n "${PYTHON_BIN:-}" ]; then
  if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
    echo "[ERROR] Explicit PYTHON_BIN was not found: $PYTHON_BIN" >&2
    exit 1
  fi
else
  PYTHON_BIN=""
  for candidate in python3.12 python3.11 python3; do
    if command -v "$candidate" >/dev/null 2>&1 && python_meets_minimum "$candidate"; then
      PYTHON_BIN="$candidate"
      break
    fi
  done
fi

if [ -z "$PYTHON_BIN" ] || ! python_meets_minimum "$PYTHON_BIN"; then
  echo "[ERROR] Python 3.11 or newer was not found. Set PYTHON_BIN=/path/to/python and rerun." >&2
  exit 1
fi

if [ "$USE_SYSTEM_SITE_WAS_SET" = "1" ]; then
  SURFACEKIT_USE_SYSTEM_SITE_PACKAGES="$(normalize_bool "$SURFACEKIT_USE_SYSTEM_SITE_PACKAGES")"
else
  if ask_yes_no "Use cluster/system Python packages if available?" "yes"; then
    SURFACEKIT_USE_SYSTEM_SITE_PACKAGES="1"
  else
    SURFACEKIT_USE_SYSTEM_SITE_PACKAGES="0"
  fi
fi

echo "[INFO] Using Python: $($PYTHON_BIN --version)"
echo "[INFO] Virtual environment: $SURFACEKIT_VENV"
echo "[INFO] Use system site packages: $SURFACEKIT_USE_SYSTEM_SITE_PACKAGES"

create_venv() {
  if [ "$SURFACEKIT_USE_SYSTEM_SITE_PACKAGES" = "1" ]; then
    echo "[INFO] Creating venv with access to system site packages."
    "$PYTHON_BIN" -m venv --system-site-packages "$SURFACEKIT_VENV"
  else
    echo "[INFO] Creating isolated venv."
    "$PYTHON_BIN" -m venv "$SURFACEKIT_VENV"
  fi
}

venv_uses_system_site_packages() {
  local pyvenv_cfg="$SURFACEKIT_VENV/pyvenv.cfg"
  [ -f "$pyvenv_cfg" ] && grep -qiE '^include-system-site-packages[[:space:]]*=[[:space:]]*true' "$pyvenv_cfg"
}

created_venv=0
if [ ! -d "$SURFACEKIT_VENV" ]; then
  create_venv
  created_venv=1
elif [ "$SURFACEKIT_USE_SYSTEM_SITE_PACKAGES" = "1" ] && ! venv_uses_system_site_packages; then
  echo "[WARN] Existing venv was not created with --system-site-packages."
  echo "[WARN] It may not be able to read cluster-installed Python packages."
  if ask_yes_no "Rebuild this venv to enable system site packages?" "no"; then
    backup="${SURFACEKIT_VENV}.backup-$(date +%Y%m%d-%H%M%S)"
    echo "[INFO] Moving existing venv to $backup"
    mv "$SURFACEKIT_VENV" "$backup"
    create_venv
    created_venv=1
  else
    echo "[INFO] Keeping existing venv."
  fi
fi

# shellcheck disable=SC1091
source "$SURFACEKIT_VENV/bin/activate"

BUILD_TOOL_IMPORTS=("pip" "setuptools" "wheel")
missing_build_tools=()

collect_missing_build_tools() {
  missing_build_tools=()
  local import_name
  for import_name in "${BUILD_TOOL_IMPORTS[@]}"; do
    if python -c "import ${import_name}" >/dev/null 2>&1; then
      echo "[OK] Build tool available: ${import_name}"
    else
      echo "[MISS] Build tool missing: ${import_name}"
      missing_build_tools+=("$import_name")
    fi
  done
}

case "$SURFACEKIT_UPGRADE_PIP" in
  auto)
    collect_missing_build_tools
    if [ "${#missing_build_tools[@]}" -gt 0 ]; then
      if [[ " ${missing_build_tools[*]} " == *" pip "* ]]; then
        echo "[ERROR] pip is unavailable in the virtual environment. Ensure Python includes ensurepip." >&2
        exit 1
      fi
      run_with_retry "installing missing build tools" python -m pip install "${missing_build_tools[@]}"
    else
      echo "[INFO] Reusing available pip/setuptools/wheel without upgrading them."
    fi
    ;;
  1|yes|true)
    run_with_retry "pip tooling upgrade" python -m pip install --upgrade pip setuptools wheel
    ;;
  0|no|false)
    echo "[INFO] Pip tooling upgrade disabled by SURFACEKIT_UPGRADE_PIP=0."
    ;;
  *)
    echo "[ERROR] SURFACEKIT_UPGRADE_PIP must be auto, 1, or 0." >&2
    exit 1
    ;;
esac

DEPENDENCY_IMPORTS=("ase" "networkx" "pymatgen" "mp_api" "numpy" "scipy" "matplotlib")
missing_packages=()

pip_name_for_import() {
  case "$1" in
    mp_api) echo "mp-api" ;;
    *) echo "$1" ;;
  esac
}

collect_missing_dependency_packages() {
  missing_packages=()
  local import_name
  local pip_name
  for import_name in "${DEPENDENCY_IMPORTS[@]}"; do
    if python -c "import ${import_name}" >/dev/null 2>&1; then
      echo "[OK] Python dependency available: ${import_name}"
    else
      pip_name="$(pip_name_for_import "$import_name")"
      echo "[MISS] Python dependency missing: ${import_name} (${pip_name})"
      missing_packages+=("$pip_name")
    fi
  done
}

install_missing_dependencies() {
  collect_missing_dependency_packages
  if [ "${#missing_packages[@]}" -gt 0 ]; then
    echo "[INFO] Installing missing Python dependencies: ${missing_packages[*]}"
    run_with_retry "installing missing Python dependencies" python -m pip install "${missing_packages[@]}"
  else
    echo "[INFO] All required Python dependencies are already importable."
  fi
}

case "$SURFACEKIT_INSTALL_DEPS" in
  missing|auto)
    install_missing_dependencies
    ;;
  1|yes|true)
    echo "[INFO] Force installing Python dependencies from requirements-linux.txt"
    if ! run_with_retry "force installing requirements-linux.txt" python -m pip install -r requirements-linux.txt; then
      if is_interactive && ask_yes_no "Try installing only missing dependencies instead?" "yes"; then
        install_missing_dependencies
      else
        exit 1
      fi
    fi
    ;;
  0|no|false)
    echo "[INFO] Dependency installation disabled by SURFACEKIT_INSTALL_DEPS=0."
    ;;
  *)
    echo "[ERROR] SURFACEKIT_INSTALL_DEPS must be missing, auto, 1, or 0." >&2
    exit 1
    ;;
esac

echo "[INFO] Installing SiMatKit v${SIMATKIT_VERSION} source package without dependency re-resolution."
run_with_retry "installing SiMatKit source package" python -m pip install -e . --no-deps --no-build-isolation

echo "[INFO] Checking Python dependencies after SiMatKit install."
collect_missing_dependency_packages
if [ "${#missing_packages[@]}" -gt 0 ]; then
  echo "[WARN] Some Python dependencies are still missing: ${missing_packages[*]}"
  if is_interactive && ask_yes_no "Install missing dependencies now?" "yes"; then
    run_with_retry "installing missing Python dependencies" python -m pip install "${missing_packages[@]}"
    collect_missing_dependency_packages
  else
    echo "[INFO] Missing dependencies were not installed automatically."
  fi
fi

if [ "${#missing_packages[@]}" -gt 0 ]; then
  echo "[WARN] SiMatKit was installed, but some optional/runtime dependencies are missing."
  echo "[WARN] Missing packages: ${missing_packages[*]}"
  echo "[WARN] Re-run with SURFACEKIT_INSTALL_DEPS=missing or set PIP_INDEX_URL to a working mirror."
else
  echo "[INFO] Dependency check passed."
fi

echo
echo "[OK] SiMatKit v${SIMATKIT_VERSION} installed."
echo "Activate with: source $SURFACEKIT_VENV/bin/activate"
echo "Run: surfacekit --help"
