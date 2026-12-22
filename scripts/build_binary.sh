#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

PYTHON_BIN="${PYTHON_BIN:-python3}"
VERSION_DATE="${VERSION_DATE:-$(date +%Y%m%d)}"

if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
  echo "[ERROR] $PYTHON_BIN not found. Set PYTHON_BIN=/path/to/python3 and rerun." >&2
  exit 1
fi

echo "[INFO] Using Python: $("$PYTHON_BIN" --version)"
"$PYTHON_BIN" -m pip install --upgrade pip setuptools wheel
"$PYTHON_BIN" -m pip install -r requirements-linux.txt
"$PYTHON_BIN" -m pip install "mp-api" "pyinstaller"
"$PYTHON_BIN" -m pip install .

LEGACY_SCRIPTS=(
  "clusters_generic.py"
  "surface_slabs.py"
  "surface_adsorption_dual_mode_revised.py"
  "surface_symmetry_adsorption_v15.py"
  "surface_symmetry_workflow_special4_fixed_v4.py"
  "bulk_vasp_symm_scan_modified_v4_scale3.py"
  "lattice_opt_workflow_menu_input_checked_v3_preserve_primitive_basis.py"
  "mp-elements_readable_summary.py"
  "job_info_analyzer_fixed.py"
  "kill_jobs_from_submitted_ids.py"
  "wallpaper-asu.py"
)

ADD_DATA=("--add-data" "surface_workflow/data:surface_workflow/data")
for script in "${LEGACY_SCRIPTS[@]}"; do
  if [[ -f "$script" ]]; then
    ADD_DATA+=("--add-data" "$script:.")
  else
    echo "[WARN] Missing legacy script: $script"
  fi
done

"$PYTHON_BIN" -m PyInstaller \
  --clean \
  --onefile \
  --name surfacekit \
  --collect-all ase \
  --collect-all pymatgen \
  --collect-all mp_api \
  --collect-all monty \
  --collect-all spglib \
  "${ADD_DATA[@]}" \
  surface_workflow/__main__.py

chmod +x dist/surfacekit

PACKAGE_ROOT="dist/surfacekit-linux-binary-${VERSION_DATE}"
rm -rf "$PACKAGE_ROOT"
mkdir -p "$PACKAGE_ROOT"
cp dist/surfacekit "$PACKAGE_ROOT/surfacekit"
cp README_BINARY_LINUX.md "$PACKAGE_ROOT/README_BINARY_LINUX.md"
cp workflow.toml.example "$PACKAGE_ROOT/workflow.toml.example"

tar -C dist -czf "dist/surfacekit-linux-binary-${VERSION_DATE}.tar.gz" "surfacekit-linux-binary-${VERSION_DATE}"

echo
echo "[OK] Binary created: dist/surfacekit"
echo "[OK] Package created: dist/surfacekit-linux-binary-${VERSION_DATE}.tar.gz"
