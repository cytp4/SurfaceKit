"""Native private-key path picker for the Windows desktop workbench."""
import json
from pathlib import Path
import subprocess
import sys
from threading import Lock


_dialog_lock = Lock()
_PICK_FILE = """
import json
from pathlib import Path
import tkinter as tk
from tkinter import filedialog

root = tk.Tk()
root.withdraw()
root.attributes('-topmost', True)
try:
    ssh_dir = Path.home() / '.ssh'
    selected = filedialog.askopenfilename(
        parent=root, title='Select a local SSH private key',
        initialdir=str(ssh_dir if ssh_dir.is_dir() else Path.home()),
        filetypes=[('All files', '*')],
    )
    print(json.dumps(selected))
finally:
    root.destroy()
"""


def pick_private_key_path() -> str | None:
    """Return only the selected path. The chooser does not read key contents."""
    if not _dialog_lock.acquire(blocking=False):
        raise ValueError('文件选择窗口已经打开，请切换到该窗口。')
    try:
        try:
            result = subprocess.run(
                [sys.executable, '-I', '-B', '-c', _PICK_FILE],
                capture_output=True, timeout=180,
                creationflags=subprocess.CREATE_NO_WINDOW,
            )
        except subprocess.TimeoutExpired as exc:
            raise ValueError('文件选择已超时，可重新打开或手动输入路径。') from exc
        except OSError as exc:
            raise ValueError('无法打开本机文件选择窗口，请手动输入路径。') from exc
        if result.returncode != 0:
            raise ValueError('无法打开本机文件选择窗口，请手动输入路径。')
        try:
            selected = Path(value) if (value := json.loads(result.stdout)) else None
        except (ValueError, TypeError) as exc:
            raise ValueError('无法获取所选文件的路径，请手动输入路径。') from exc
        return str(selected) if selected else None
    finally:
        _dialog_lock.release()
