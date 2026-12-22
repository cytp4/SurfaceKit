#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import subprocess
from pathlib import Path


def read_job_ids(file_path: Path):
    job_ids = []

    if not file_path.is_file():
        raise FileNotFoundError(f"未找到文件: {file_path}")

    with file_path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            # 跳过表头
            if line.lower().startswith("directory") or line.lower().startswith("jobid"):
                continue

            parts = line.split()
            if not parts:
                continue

            # 默认最后一列是作业号
            job_id = parts[-1].strip()

            if job_id.isdigit():
                job_ids.append(job_id)
            else:
                print(f"跳过无法识别的行: {line}")

    return job_ids


def kill_job(job_id: str):
    cmd = ["qdel", job_id]
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode == 0:
        print(f"已删除作业: {job_id}")
    else:
        print(f"删除失败: {job_id}")
        if result.stdout.strip():
            print(f"stdout: {result.stdout.strip()}")
        if result.stderr.strip():
            print(f"stderr: {result.stderr.strip()}")


def main():
    file_path = Path("submitted_job_ids.txt")

    try:
        job_ids = read_job_ids(file_path)
    except Exception as e:
        print(f"读取文件失败: {e}")
        return

    if not job_ids:
        print("未找到可删除的作业号。")
        return

    print(f"共找到 {len(job_ids)} 个作业号，开始执行 qdel...\n")

    for job_id in job_ids:
        kill_job(job_id)

    print("\n处理完成。")


if __name__ == "__main__":
    main()
