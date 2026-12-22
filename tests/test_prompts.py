from __future__ import annotations

import io
import os
import select
import subprocess
import sys
import time
import types
import unittest
from unittest.mock import patch

from surface_workflow.interface import prompts


class PromptEditingTests(unittest.TestCase):
    def test_linux_line_editing_binds_ctrl_h_del_and_delete_key(self) -> None:
        calls: list[str] = []
        fake_readline = types.SimpleNamespace(parse_and_bind=calls.append)
        prompts._LINE_EDITING_CONFIGURED = False
        stdin = types.SimpleNamespace(isatty=lambda: True)
        with (
            patch.object(prompts.os, "name", "posix"),
            patch.object(prompts.sys, "stdin", stdin),
            patch.dict("sys.modules", {"readline": fake_readline}),
        ):
            prompts.configure_line_editing()
        self.assertIn('"\\C-h": backward-delete-char', calls)
        self.assertIn('"\\C-?": backward-delete-char', calls)
        self.assertIn('"\\e[3~": delete-char', calls)

    def test_numeric_helpers_retry_invalid_values(self) -> None:
        with patch("builtins.input", side_effect=["bad", "-1", "2"]), patch("sys.stdout", new=io.StringIO()):
            self.assertEqual(prompts.ask_int("Value", 1, minimum=1), 2)
        with patch("builtins.input", side_effect=["bad", "0", "0.35"]), patch("sys.stdout", new=io.StringIO()):
            self.assertAlmostEqual(prompts.ask_float("Tolerance", 0.35, minimum=0.01), 0.35)
        with patch("builtins.input", side_effect=["1", "2 3"]), patch("sys.stdout", new=io.StringIO()):
            self.assertEqual(prompts.ask_int_tuple("Size", 2, "5 5", minimum=1), (2, 3))

    def test_read_input_passes_the_complete_prompt_to_input(self) -> None:
        prompts._LINE_EDITING_CONFIGURED = True
        with patch("builtins.input", return_value="2") as mocked:
            self.assertEqual(prompts.read_input("Value [1]: "), "2")
        mocked.assert_called_once_with("Value [1]: ")

    @unittest.skipIf(os.name == "nt", "POSIX pseudo-terminal regression")
    def test_posix_pseudo_terminal_accepts_backspace_and_del(self) -> None:
        import pty

        code = (
            "from surface_workflow.interface.prompts import ask_int; "
            "print('RESULT=' + str(ask_int('Value', 1, minimum=1)))"
        )
        for erase in (b"\x08", b"\x7f"):
            with self.subTest(erase=erase):
                master, slave = pty.openpty()
                process = subprocess.Popen(
                    [sys.executable, "-c", code],
                    stdin=slave,
                    stdout=slave,
                    stderr=slave,
                    close_fds=True,
                )
                os.close(slave)
                output = bytearray()
                try:
                    os.write(master, b"1" + erase + b"2\n")
                    deadline = time.time() + 5.0
                    while time.time() < deadline:
                        ready, _, _ = select.select([master], [], [], 0.1)
                        if ready:
                            try:
                                output.extend(os.read(master, 4096))
                            except OSError:
                                break
                        if process.poll() is not None:
                            break
                    process.wait(timeout=2.0)
                finally:
                    os.close(master)
                    if process.poll() is None:
                        process.kill()
                self.assertIn(b"RESULT=2", bytes(output))
                self.assertIn(b"Value [1]:", bytes(output))


if __name__ == "__main__":
    unittest.main()
