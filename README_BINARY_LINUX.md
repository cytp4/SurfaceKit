# SiMatKit v0.1.50 Linux Binary

This package contains a single-file Linux executable named `surfacekit`.
It installs SiMatKit v0.1.50, the Surface and Interface Materials Toolkit, for Linux VASP calculation servers where users want to run without activating a Python virtual environment.

## Install

```bash
tar -xzf surfacekit-linux-binary-YYYYMMDD.tar.gz
cd surfacekit-linux-binary-YYYYMMDD
chmod +x surfacekit
mkdir -p ~/bin
cp surfacekit ~/bin/
```

Make sure `~/bin` is on `PATH`, then test:

```bash
surfacekit --help
surfacekit
```

You may also install system-wide if you have permission:

```bash
sudo cp surfacekit /usr/local/bin/surfacekit
```

## Configure

Run `surfacekit` in your calculation/project directory. SiMatKit will create or use `workflow.toml` in that directory.

You can start from the example config:

```bash
cp workflow.toml.example workflow.toml
surfacekit
```

Typical settings to check in the menu:

- `01 Project / Configuration -> 04 Check / configure POTCAR paths`
- `01 Project / Configuration -> 05 Check scheduler / queue settings`

## Notes

- VASP POTCAR files are not included.
- The executable still calls server commands such as `bsub`, `bqueues`, `bhosts`, `vim`, and `less` when those features are used.
- The binary should be built on the target server or on a compatible Linux system. Packages such as `pymatgen`, `numpy`, `scipy`, and `spglib` include native libraries, so cross-distribution portability is not guaranteed.
- If the binary fails on a server because of system library compatibility, use the source deployment package and `install_linux.sh` instead.

## Quick Checks

```bash
surfacekit --help
surfacekit init
surfacekit mp api-status
surfacekit cluster generate --elements H --sizes 1 --combo-mode all --output-root clusters --no-vasp
```
