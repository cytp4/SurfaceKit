#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
job_info_analyzer_fixed.py

Analyze LSF jobs and, when the job directory looks like a VASP job,
collect basic INCAR/KPOINTS/POSCAR/CONTCAR/OUTCAR information.

Main improvements over the previous version:
  1. Decode bjobs output from bytes with fallback encodings to avoid
     UnicodeDecodeError caused by non-UTF-8 text in LSF output.
  2. Use both "Execution CWD <...>" and fallback "CWD <...>" from bjobs -l.
  3. Cache bjobs -l results to avoid querying the same job repeatedly.
  4. Detect OUTCAR/POSCAR/CONTCAR in NEB image folders such as 00, 01, 02, ...
  5. Avoid saying a job is definitely not executed when it may be non-VASP.
"""

import os
import re
import sys
import math
import locale
import subprocess
from typing import List, Tuple, Dict, Optional, Any


# ============================================================
# Encoding-safe text helpers
# ============================================================
def decode_bytes(data: bytes) -> str:
    """Decode bytes robustly. LSF output may contain non-UTF-8 text."""
    if data is None:
        return ""

    encodings = [
        "utf-8",
        "gb18030",   # robust for GBK/GB2312 Chinese text
        "gbk",
        locale.getpreferredencoding(False),
        "latin-1",
    ]

    tried = set()
    for enc in encodings:
        if not enc or enc.lower() in tried:
            continue
        tried.add(enc.lower())
        try:
            return data.decode(enc)
        except UnicodeDecodeError:
            continue
        except LookupError:
            continue

    return data.decode("utf-8", errors="replace")


def read_text_file(path: str) -> str:
    """Read a text file robustly; never fail only because of encoding."""
    with open(path, "rb") as f:
        return decode_bytes(f.read())


def read_text_lines(path: str) -> List[str]:
    return read_text_file(path).splitlines()


# ============================================================
# Run shell command
# ============================================================
def run_command(cmd: List[str]) -> str:
    """
    Run a shell command and return decoded stdout.

    Important: do not use subprocess.run(..., text=True) here.
    Python would decode stdout using the default locale/UTF-8 and may crash
    when bjobs output contains GBK or other non-UTF-8 bytes.
    """
    try:
        result = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
    except FileNotFoundError:
        raise RuntimeError(f"Command not found: {cmd[0]}. Please ensure LSF/bjobs is available.")

    stdout = decode_bytes(result.stdout)
    stderr = decode_bytes(result.stderr)

    if result.returncode != 0:
        err = stderr.strip() if stderr.strip() else "Unknown error"
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\n{err}")

    return stdout


# ============================================================
# Simple table formatter
# ============================================================
def format_table(headers: List[str], rows: List[List[str]]) -> str:
    if not rows:
        widths = [len(str(h)) for h in headers]
    else:
        widths = [len(str(h)) for h in headers]
        for row in rows:
            for i, cell in enumerate(row):
                widths[i] = max(widths[i], len(str(cell)))

    def fmt_row(row: List[str]) -> str:
        return " | ".join(str(cell).ljust(widths[i]) for i, cell in enumerate(row))

    sep = "-+-".join("-" * w for w in widths)

    lines = [fmt_row(headers), sep]
    for row in rows:
        lines.append(fmt_row(row))
    return "\n".join(lines)


# ============================================================
# Get all JOBIDs from "bjobs -u username"
# ============================================================
def get_jobids(username: str) -> List[str]:
    output = run_command(["bjobs", "-u", username])
    lines = output.strip().splitlines()

    if len(lines) <= 1:
        return []

    jobids = []
    for line in lines[1:]:
        line = line.strip()
        if not line:
            continue
        # Also accept simple LSF array IDs such as 12345[7].
        m = re.match(r"^(\d+(?:\[\d+\])?)\s+", line)
        if m:
            jobids.append(m.group(1))

    return jobids


# ============================================================
# Normalize wrapped CWD path
# ============================================================
def normalize_wrapped_path(path_text: str) -> str:
    """
    Normalize a path extracted from <...> in bjobs -l.

    LSF may wrap long paths across multiple lines. In most bjobs outputs,
    wrapped path fragments should be concatenated directly rather than joined
    with spaces.
    """
    lines = path_text.splitlines()
    cleaned_parts = []

    for line in lines:
        part = line.strip()
        if part:
            cleaned_parts.append(part)

    path = "".join(cleaned_parts)
    path = path.strip().strip("<>").strip()
    path = re.sub(r"/{2,}", "/", path)
    return path


# ============================================================
# Extract CWD from "bjobs -l JOBID"
# ============================================================
def extract_angle_field(output: str, label: str) -> Optional[str]:
    """Extract label <...> from possibly wrapped bjobs -l output."""
    pattern = rf"\b{re.escape(label)}\s*<(.+?)>"
    m = re.search(pattern, output, flags=re.DOTALL)
    if not m:
        return None
    return normalize_wrapped_path(m.group(1))


def get_job_cwd_info(jobid: str, bjobs_l_cache: Dict[str, str]) -> Tuple[Optional[str], str]:
    """
    Return (cwd, source_label).

    For running jobs, LSF may provide "Execution CWD".
    For pending jobs, it often provides only "CWD". The previous script only
    searched for "Execution CWD", so some pending jobs were shown as unresolved.
    """
    if jobid not in bjobs_l_cache:
        bjobs_l_cache[jobid] = run_command(["bjobs", "-l", jobid])
    output = bjobs_l_cache[jobid]

    cwd = extract_angle_field(output, "Execution CWD")
    if cwd:
        return cwd, "Execution CWD"

    cwd = extract_angle_field(output, "CWD")
    if cwd:
        return cwd, "CWD"

    return None, "not found"


# ============================================================
# File helpers
# ============================================================
def is_nonempty_file(path: str) -> bool:
    try:
        return os.path.isfile(path) and os.path.getsize(path) > 0
    except OSError:
        return False


def list_neb_image_dirs(workdir: str) -> List[str]:
    """Return NEB-like image folders: 00, 01, 02, ..."""
    if not os.path.isdir(workdir):
        return []

    dirs = []
    for name in os.listdir(workdir):
        full = os.path.join(workdir, name)
        if os.path.isdir(full) and re.fullmatch(r"\d+", name):
            dirs.append(full)

    def key_func(path: str) -> int:
        return int(os.path.basename(path))

    return sorted(dirs, key=key_func)


def find_first_existing_file(paths: List[str]) -> Optional[str]:
    for p in paths:
        if is_nonempty_file(p):
            return p
    return None


def find_vasp_file(workdir: str, filenames: List[str], search_neb_images: bool = True) -> Optional[str]:
    candidates = [os.path.join(workdir, fn) for fn in filenames]

    if search_neb_images:
        for image_dir in list_neb_image_dirs(workdir):
            for fn in filenames:
                candidates.append(os.path.join(image_dir, fn))

    return find_first_existing_file(candidates)


# ============================================================
# Parse INCAR
# ============================================================
def parse_incar(incar_path: str) -> Dict[str, Optional[str]]:
    keys = ["ALGO", "NPAR", "IBRION", "EDIFFG", "LREAL", "PREC"]
    result = {key: None for key in keys}

    if not os.path.isfile(incar_path):
        return result

    for raw_line in read_text_lines(incar_path):
        # Remove inline comments. This is simple but works for normal INCAR lines.
        line = raw_line.split("!")[0].split("#")[0].strip()
        if not line:
            continue

        m = re.match(r"^\s*([A-Za-z_]+)\s*=\s*(.+?)\s*$", line)
        if not m:
            continue

        key = m.group(1).upper()
        value = m.group(2).strip()

        if key in result:
            result[key] = value

    return result


# ============================================================
# Parse KPOINTS
# ============================================================
def parse_kpoints(kpoints_path: str) -> Optional[Tuple[int, int, int]]:
    if not os.path.isfile(kpoints_path):
        return None

    lines = [line.strip() for line in read_text_lines(kpoints_path) if line.strip()]
    if len(lines) < 4:
        return None

    # Normal automatic mesh format:
    #   line 1: comment
    #   line 2: 0
    #   line 3: Gamma/Monkhorst-Pack
    #   line 4: nk1 nk2 nk3
    # Some files may have extra/comment lines, so try all lines after line 2.
    for line in lines[3:]:
        parts = line.split()
        if len(parts) < 3:
            continue
        try:
            return int(parts[0]), int(parts[1]), int(parts[2])
        except ValueError:
            continue

    return None


# ============================================================
# Vector length
# ============================================================
def vec_length(v: List[float]) -> float:
    return math.sqrt(sum(x * x for x in v))


# ============================================================
# Parse POSCAR / CONTCAR
# ============================================================
def parse_poscar_or_contcar(structure_path: str) -> Dict[str, Any]:
    if not os.path.isfile(structure_path):
        raise FileNotFoundError(f"{structure_path} not found.")

    raw_lines = read_text_lines(structure_path)
    lines = [line.strip() for line in raw_lines if line.strip() != ""]
    if len(lines) < 8:
        raise ValueError(f"{structure_path} does not look like a valid POSCAR/CONTCAR.")

    comment = lines[0]
    scale = float(lines[1])

    # Note: this script handles the usual positive scale factor format.
    # Negative POSCAR scale means target cell volume and is not interpreted here.
    if scale < 0:
        raise ValueError("Negative POSCAR scale factor is not supported by this lightweight parser.")

    a1 = [float(x) for x in lines[2].split()[:3]]
    a2 = [float(x) for x in lines[3].split()[:3]]
    a3 = [float(x) for x in lines[4].split()[:3]]

    lattice = [
        [scale * x for x in a1],
        [scale * x for x in a2],
        [scale * x for x in a3],
    ]

    line5_parts = lines[5].split()

    if all(re.fullmatch(r"\d+", x) for x in line5_parts):
        elements = [f"X{i+1}" for i in range(len(line5_parts))]
        counts = [int(x) for x in line5_parts]
        idx = 6
    else:
        elements = line5_parts
        counts = [int(x) for x in lines[6].split()]
        idx = 7

    natoms = sum(counts)

    selective = False
    if idx < len(lines):
        selective_line = lines[idx].strip().lower()
        if selective_line == "s" or selective_line.startswith("selective"):
            selective = True
            idx += 1

    if idx >= len(lines):
        raise ValueError(f"Cannot find coordinate mode in {structure_path}.")

    coord_mode_line = lines[idx].strip()
    idx += 1

    if coord_mode_line.lower().startswith("d"):
        coord_mode = "Direct"
    elif coord_mode_line.lower().startswith("c") or coord_mode_line.lower().startswith("k"):
        coord_mode = "Cartesian"
    else:
        raise ValueError(f"Unknown coordinate mode '{coord_mode_line}' in {structure_path}.")

    if idx + natoms > len(lines):
        raise ValueError(f"Not enough atomic coordinates in {structure_path}.")

    coords = []
    sd_flags = []

    for i in range(natoms):
        parts = lines[idx + i].split()
        if len(parts) < 3:
            raise ValueError(f"Invalid atomic coordinate line in {structure_path}: {lines[idx + i]}")

        xyz = [float(parts[0]), float(parts[1]), float(parts[2])]
        coords.append(xyz)

        if selective and len(parts) >= 6:
            sd_flags.append(parts[3:6])
        else:
            sd_flags.append(None)

    cart_coords = []
    if coord_mode == "Direct":
        for f1, f2, f3 in coords:
            x = f1 * lattice[0][0] + f2 * lattice[1][0] + f3 * lattice[2][0]
            y = f1 * lattice[0][1] + f2 * lattice[1][1] + f3 * lattice[2][1]
            z = f1 * lattice[0][2] + f2 * lattice[1][2] + f3 * lattice[2][2]
            cart_coords.append([x, y, z])
    else:
        for x, y, z in coords:
            cart_coords.append([scale * x, scale * y, scale * z])

    return {
        "comment": comment,
        "scale": scale,
        "lattice": lattice,
        "elements": elements,
        "counts": counts,
        "coord_mode": coord_mode,
        "coords": coords,
        "cart_coords": cart_coords,
        "natoms": natoms,
        "selective": selective,
        "sd_flags": sd_flags,
    }


# ============================================================
# Calculate products
# ============================================================
def calculate_k_lattice_products(struct_info: Dict[str, Any], kmesh: Tuple[int, int, int]) -> Dict[str, float]:
    lattice = struct_info["lattice"]
    k1, k2, k3 = kmesh

    a1_len = vec_length(lattice[0])
    a2_len = vec_length(lattice[1])
    a3_len = vec_length(lattice[2])

    return {
        "a1_len": a1_len,
        "a2_len": a2_len,
        "a3_len": a3_len,
        "k1": k1,
        "k2": k2,
        "k3": k3,
        "p1": a1_len * k1,
        "p2": a2_len * k2,
        "p3": a3_len * k3,
    }


# ============================================================
# Estimate vacuum size along z
# ============================================================
def estimate_vacuum_z(struct_info: Dict[str, Any]) -> Optional[float]:
    lattice = struct_info["lattice"]
    a3_len = vec_length(lattice[2])

    if a3_len <= 1.0e-12:
        return None

    coords = struct_info["coords"]
    mode = struct_info["coord_mode"]

    if not coords:
        return None

    if mode == "Direct":
        frac_z = [c[2] % 1.0 for c in coords]
    else:
        # This is a simple estimate for usual slab cells where a3 is close to z.
        cart_coords = struct_info["cart_coords"]
        frac_z = [(c[2] / a3_len) % 1.0 for c in cart_coords]

    frac_z.sort()

    if len(frac_z) == 1:
        return a3_len

    gaps = []
    for i in range(len(frac_z) - 1):
        gaps.append(frac_z[i + 1] - frac_z[i])
    gaps.append(frac_z[0] + 1.0 - frac_z[-1])

    largest_gap = max(gaps)
    vacuum = largest_gap * a3_len
    return vacuum


# ============================================================
# Prefer valid CONTCAR, otherwise valid POSCAR
# Supports normal VASP folder and NEB image folders.
# ============================================================
def find_structure_file(workdir: str) -> Optional[str]:
    return find_vasp_file(workdir, ["CONTCAR", "POSCAR"], search_neb_images=True)


# ============================================================
# Read the first line of OUTCAR
# Supports normal VASP folder and NEB image folders.
# ============================================================
def find_outcar_file(workdir: str) -> Optional[str]:
    return find_vasp_file(workdir, ["OUTCAR"], search_neb_images=True)


def read_outcar_first_line(outcar_path: Optional[str]) -> Optional[str]:
    if not outcar_path or not os.path.isfile(outcar_path):
        return None

    try:
        with open(outcar_path, "rb") as f:
            first_line = decode_bytes(f.readline())
        return first_line.rstrip("\n")
    except Exception:
        return None


# ============================================================
# Non-VASP hint
# ============================================================
def detect_non_vasp_hint(workdir: str) -> Optional[str]:
    try:
        names = os.listdir(workdir)
    except Exception:
        return None

    lower_names = [n.lower() for n in names]
    if any(n.endswith((".gjf", ".com", ".chk")) for n in lower_names):
        return "Directory contains Gaussian-like files (*.gjf/*.com/*.chk); this may be a non-VASP job."
    if any(n in ("input", "input.in", "qe.in") for n in lower_names):
        return "Directory contains generic/QE-like input files; this may be a non-VASP job."
    return None


# ============================================================
# Analyze one work directory
# ============================================================
def analyze_job_directory(workdir: str) -> Dict[str, Any]:
    result: Dict[str, Any] = {
        "workdir": workdir,
        "incar": None,
        "incar_file": None,
        "kmesh": None,
        "kpoints_file": None,
        "structure_file": None,
        "products": None,
        "vacuum_z": None,
        "outcar_file": None,
        "outcar_first_line": None,
        "has_outcar": False,
        "errors": [],
    }

    # OUTCAR: root or NEB image folders.
    outcar_file = find_outcar_file(workdir)
    result["outcar_file"] = outcar_file
    outcar_first_line = read_outcar_first_line(outcar_file)
    result["outcar_first_line"] = outcar_first_line
    result["has_outcar"] = outcar_first_line is not None

    # INCAR: normally root; fallback to image folders if necessary.
    incar_path = find_vasp_file(workdir, ["INCAR"], search_neb_images=True)
    if incar_path:
        result["incar_file"] = incar_path
        result["incar"] = parse_incar(incar_path)
    else:
        result["errors"].append("INCAR not found.")

    # KPOINTS: normally root; fallback to image folders if necessary.
    kpoints_path = find_vasp_file(workdir, ["KPOINTS"], search_neb_images=True)
    if kpoints_path:
        result["kpoints_file"] = kpoints_path
        result["kmesh"] = parse_kpoints(kpoints_path)
        if result["kmesh"] is None:
            result["errors"].append(f"Failed to parse KPOINTS: {kpoints_path}")
    else:
        result["errors"].append("KPOINTS not found.")

    # Structure file: root or NEB image folders.
    structure_file = find_structure_file(workdir)
    if structure_file:
        result["structure_file"] = structure_file
        try:
            struct_info = parse_poscar_or_contcar(structure_file)

            if result["kmesh"] is not None:
                result["products"] = calculate_k_lattice_products(struct_info, result["kmesh"])

            result["vacuum_z"] = estimate_vacuum_z(struct_info)

        except Exception as e:
            result["errors"].append(f"Failed to parse structure file: {e}")
    else:
        result["errors"].append("Neither valid CONTCAR nor valid POSCAR found in root or NEB image folders.")

    hint = detect_non_vasp_hint(workdir)
    if hint:
        result["errors"].append(hint)

    return result


# ============================================================
# Build text blocks
# ============================================================
def build_job_overview_table(job_entries: List[Tuple[str, str, str]]) -> str:
    headers = ["JOBID", "CWD source", "CWD"]
    rows = [[jid, source, cwd] for jid, source, cwd in job_entries]
    return format_table(headers, rows)


def build_incar_table(incar_dict: Optional[Dict[str, Optional[str]]]) -> str:
    headers = ["Parameter", "Value"]
    keys = ["ALGO", "NPAR", "IBRION", "EDIFFG", "LREAL", "PREC"]

    if incar_dict is None:
        rows = [["INCAR", "not available"]]
    else:
        rows = [[key, str(incar_dict.get(key))] for key in keys]

    return format_table(headers, rows)


def build_products_table(products: Optional[Dict[str, float]]) -> str:
    headers = ["Direction", "Lattice length (Å)", "KPOINTS", "Product"]
    if products is None:
        rows = [["N/A", "N/A", "N/A", "cannot calculate"]]
    else:
        rows = [
            ["1", f"{products['a1_len']:.6f}", str(products["k1"]), f"{products['p1']:.3f}"],
            ["2", f"{products['a2_len']:.6f}", str(products["k2"]), f"{products['p2']:.3f}"],
            ["3", f"{products['a3_len']:.6f}", str(products["k3"]), f"{products['p3']:.3f}"],
        ]
    return format_table(headers, rows)


def build_job_report(jobid: str, cwd: str, cwd_source: str, analysis: Dict[str, Any]) -> str:
    lines = []
    lines.append("=" * 100)
    lines.append(f"JOBID: {jobid}")
    lines.append(f"CWD source: {cwd_source}")
    lines.append(f"CWD: {cwd}")
    lines.append("-" * 100)

    if analysis["has_outcar"]:
        lines.append(f"OUTCAR file: {analysis['outcar_file']}")
        lines.append(f"OUTCAR first line: {analysis['outcar_first_line']}")
    else:
        lines.append("OUTCAR first line: OUTCAR not found in root or NEB image folders")

    lines.append("")
    lines.append("INCAR parameters:")
    if analysis.get("incar_file"):
        lines.append(f"INCAR file: {analysis['incar_file']}")
    lines.append(build_incar_table(analysis["incar"]))
    lines.append("")

    if analysis.get("kpoints_file"):
        lines.append(f"KPOINTS file: {analysis['kpoints_file']}")
    lines.append(f"KPOINTS mesh: {analysis['kmesh']}")
    lines.append(f"Structure file used: {analysis['structure_file']}")
    lines.append("")
    lines.append("KPOINTS × lattice-vector-length products:")
    lines.append(build_products_table(analysis["products"]))
    lines.append("")

    if analysis["vacuum_z"] is not None:
        lines.append(f"Estimated vacuum size along z: {analysis['vacuum_z']:.3f} Å")
    else:
        lines.append("Estimated vacuum size along z: cannot determine")

    if analysis["errors"]:
        lines.append("")
        lines.append("Notes / Warnings:")
        for err in analysis["errors"]:
            lines.append(f"  - {err}")

    return "\n".join(lines)


# ============================================================
# Safe output writer
# ============================================================
def write_report(output_filename: str, report_text: str) -> None:
    with open(output_filename, "w", encoding="utf-8", errors="replace") as f:
        f.write(report_text)


# ============================================================
# Main
# ============================================================
def main() -> None:
    username = input("Please enter the username to query: ").strip()
    if not username:
        print("Error: username cannot be empty.")
        sys.exit(1)

    output_filename = f"{username}.txt"
    bjobs_l_cache: Dict[str, str] = {}

    try:
        jobids = get_jobids(username)
    except RuntimeError as e:
        print(f"[ERROR]\n{e}")
        write_report(output_filename, f"[ERROR]\n{e}\n")
        sys.exit(1)

    report_blocks = [f"User: {username}", ""]

    if not jobids:
        msg = f"No running or pending jobs found for user: {username}"
        print(msg)
        report_blocks.append(msg)
        write_report(output_filename, "\n".join(report_blocks) + "\n")
        print(f"\nResults have been written to: {output_filename}")
        sys.exit(0)

    print(f"\nFound {len(jobids)} job(s) for user '{username}':")
    for jid in jobids:
        print(f"  - {jid}")

    print("\nCollecting job directories...\n")

    job_entries: List[Tuple[str, str, str]] = []
    unresolved_jobs: List[str] = []
    cwd_info_by_job: Dict[str, Tuple[Optional[str], str]] = {}

    for jid in jobids:
        try:
            cwd, source = get_job_cwd_info(jid, bjobs_l_cache)
            cwd_info_by_job[jid] = (cwd, source)
            if cwd:
                job_entries.append((jid, source, cwd.strip()))
            else:
                unresolved_jobs.append(jid)
        except Exception as e:
            cwd_info_by_job[jid] = (None, f"ERROR: {e}")
            unresolved_jobs.append(jid)

    overview_table = build_job_overview_table(job_entries)

    print("Job overview:")
    print(overview_table)
    if unresolved_jobs:
        print("\nJobs with unresolved CWD:")
        for jid in unresolved_jobs:
            source = cwd_info_by_job.get(jid, (None, "not found"))[1]
            print(f"  - {jid} ({source})")

    report_blocks.append(f"Found {len(jobids)} job(s) for user '{username}':")
    report_blocks.append("")
    report_blocks.append("Job overview:")
    report_blocks.append(overview_table)

    if unresolved_jobs:
        report_blocks.append("")
        report_blocks.append("Jobs with unresolved CWD:")
        for jid in unresolved_jobs:
            source = cwd_info_by_job.get(jid, (None, "not found"))[1]
            report_blocks.append(f"  - {jid} ({source})")

    report_blocks.append("")
    report_blocks.append("Starting analysis...")
    report_blocks.append("")

    print("\nStarting analysis...\n")

    executed_blocks: List[str] = []
    no_outcar_blocks: List[str] = []

    for jid in jobids:
        try:
            cwd, cwd_source = cwd_info_by_job.get(jid, (None, "not found"))

            if not cwd:
                block = "\n".join([
                    "=" * 100,
                    f"JOBID: {jid}",
                    f"CWD not found from 'bjobs -l'. Source/status: {cwd_source}",
                ])
                print(block)
                print()
                no_outcar_blocks.append(block)
                continue

            cwd = cwd.strip()

            if not os.path.isdir(cwd):
                block = "\n".join([
                    "=" * 100,
                    f"JOBID: {jid}",
                    f"CWD source: {cwd_source}",
                    f"CWD: {cwd}",
                    "Directory does not exist or is not accessible from the current login node.",
                ])
                print(block)
                print()
                no_outcar_blocks.append(block)
                continue

            analysis = analyze_job_directory(cwd)
            block = build_job_report(jid, cwd, cwd_source, analysis)

            if analysis["has_outcar"]:
                executed_blocks.append(block)
            else:
                no_outcar_blocks.append(block)

        except Exception as e:
            block = "\n".join([
                "=" * 100,
                f"JOBID: {jid}",
                f"ERROR during analysis: {e}",
            ])
            print(block)
            print()
            no_outcar_blocks.append(block)

    if executed_blocks:
        header = "Executed / running VASP-like jobs (OUTCAR found):"
        print(header)
        print()
        report_blocks.append(header)
        report_blocks.append("")
        for block in executed_blocks:
            print(block)
            print()
            report_blocks.append(block)

    if no_outcar_blocks:
        header = "Jobs without detectable OUTCAR (pending, non-VASP, inaccessible, or failed before writing OUTCAR):"
        print(header)
        print()
        report_blocks.append("")
        report_blocks.append(header)
        report_blocks.append("")
        for block in no_outcar_blocks:
            print(block)
            print()
            report_blocks.append(block)

    report_text = "\n\n".join(report_blocks) + "\n"
    write_report(output_filename, report_text)

    print("Done.")
    print(f"Results have been written to: {output_filename}")


if __name__ == "__main__":
    main()
