# 03→05 优化 bulk 计算归档（v0.1.63）

选择 `03 Bulk Workflow → 05 Export optimized bulk POSCARs to inputs/bulk` 后，
原有本地导出保持不变，并把所选扫描中能量最低、已收敛的实际计算目录完整复制到用户库。

```text
~/surfacekit_data/opt_bulk/
  Au_Fm-3m225_primitive/
    energy_vs_volume.png
    energy_vs_volume.pdf
    ENCUT_520/
      POSCAR
      CONTCAR
      INCAR
      OUTCAR
      ... 原计算目录的其他文件及子目录 ...
    ENCUT_520.archive.json
```

- `~` 是运行 surfacekit 的用户主目录，不是当前项目目录。
- 材料名称来自实际计算 POSCAR：化学式、空间群及编号、primitive/conventional 标记。
  原胞和惯用胞相同则标为 `primitive_conventional`；无法识别时明确标为 `unknown`。
- ENCUT 优先从 OUTCAR 读取实际值；没有时取 INCAR（忽略注释）。两者不同会提示。
  没有可信正值时不猜测默认 ENCUT，本地导出仍成功，归档失败原因写入清单。
- 整个计算目录原样复制，不过滤 WAVECAR、CHGCAR 等大文件；因此可能需要较大磁盘空间。
  符号链接保留为链接，不自动复制其指向的目录外数据。复制的脚本不会被执行。
- 两张图从对应扫描根目录复制到材料目录；未生成的图片只提示缺失，不伪造图片或触发重新分析。
- 不覆盖已有目录：重复归档使用 `ENCUT_520_run2` 等；不同版本的同名图增加对应计算目录后缀。
  相同图片可复用。每次归档有独立 JSON，记录来源、ENCUT、图路径及警告。
- 本地 `optimized_bulk_manifest.json`、`optimized_info.json` 和总清单新增 `library_archive` 记录。

## 拟合结构与实际计算的区别

现有本地导出优先使用 EOS/响应面拟合预测的最优晶格，它可能尚未做 VASP 验证。
归档则保存所选分析中能量最低的已收敛计算，不能将预测 POSCAR 覆盖进去，
否则 OUTCAR 和 POSCAR 会不对应。程序会提示并分别记录二者。
如需归档后续最优点验证计算，须先让对应已收敛计算纳入所选 bulk 分析。

## Python（可选）

```python
export_optimized_bulk_to_inputs(
    project, root=scan_root, archive_to_library=True,
    # archive_root="/path/to/opt_bulk",  # 可选；不填即使用用户主目录
)
```

旧 API/CLI 调用默认不增加用户库写入；普通 03→05 菜单默认开启。
归档错误不会撤销本地导出；请根据警告修复权限、磁盘空间或 ENCUT 后再运行。
