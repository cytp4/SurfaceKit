from __future__ import annotations

import os
import sys
from collections.abc import Callable, Iterable


_LINE_EDITING_CONFIGURED = False


def configure_line_editing() -> None:
    """Enable predictable Backspace/Delete editing on interactive terminals.

    Linux terminals differ in whether Backspace sends ``Ctrl-H`` or ``DEL``.
    GNU readline normally handles both, but cluster login-node configurations
    occasionally bind only one of them.  Bind both without changing redirected
    or test input.  Windows' native console editor already handles these keys.
    """

    global _LINE_EDITING_CONFIGURED
    if _LINE_EDITING_CONFIGURED:
        return
    _LINE_EDITING_CONFIGURED = True
    if os.name == "nt" or not sys.stdin.isatty():
        return
    try:
        import readline  # type: ignore

        readline.parse_and_bind('"\\C-h": backward-delete-char')
        readline.parse_and_bind('"\\C-?": backward-delete-char')
        readline.parse_and_bind('"\\e[3~": delete-char')
    except Exception:
        # input() remains usable when readline is unavailable; do not break
        # non-standard Python builds merely because enhanced editing is absent.
        return


def read_input(prompt: str) -> str:
    configure_line_editing()
    try:
        # Pass the prompt to input/readline itself.  Printing it separately
        # makes readline believe the editable line starts at column zero, so
        # deleting the only typed character can erase the visible prompt.
        return input(prompt)
    except EOFError as exc:
        raise RuntimeError(
            "No interactive input is available. Run this command in PowerShell, CMD, "
            "or Windows Terminal, or use a non-interactive subcommand."
        ) from exc


def ask_text(label: str, default: str | None = None) -> str:
    suffix = f" [{default}]" if default is not None else ""
    value = read_input(f"{label}{suffix}: ").strip()
    return value or (default or "")


def ask_choice(
    label: str,
    choices: Iterable[str],
    default: str | None = None,
    aliases: dict[str, str] | None = None,
) -> str:
    """Read one validated choice, retrying instead of aborting the workflow."""

    valid = {str(item).strip().lower(): str(item) for item in choices}
    alias_map = {str(key).strip().lower(): str(value).strip().lower() for key, value in (aliases or {}).items()}
    while True:
        raw = ask_text(label, default).strip().lower()
        normalized = alias_map.get(raw, raw)
        if normalized in valid:
            return valid[normalized]
        print("Please enter one of: " + ", ".join(valid.values()) + ".")


def _ask_number(
    label: str,
    default: str | None,
    parser: Callable[[str], int | float],
    kind: str,
    minimum: int | float | None,
    maximum: int | float | None,
) -> int | float:
    while True:
        raw = ask_text(label, default).strip()
        try:
            value = parser(raw)
        except (TypeError, ValueError):
            print(f"Please enter a valid {kind}.")
            continue
        if minimum is not None and value < minimum:
            print(f"Value must be >= {minimum}.")
            continue
        if maximum is not None and value > maximum:
            print(f"Value must be <= {maximum}.")
            continue
        return value


def ask_int(
    label: str,
    default: int | str | None = None,
    *,
    minimum: int | None = None,
    maximum: int | None = None,
) -> int:
    value = _ask_number(
        label,
        None if default is None else str(default),
        int,
        "integer",
        minimum,
        maximum,
    )
    return int(value)


def ask_float(
    label: str,
    default: float | str | None = None,
    *,
    minimum: float | None = None,
    maximum: float | None = None,
) -> float:
    value = _ask_number(
        label,
        None if default is None else str(default),
        float,
        "number",
        minimum,
        maximum,
    )
    return float(value)


def ask_int_tuple(
    label: str,
    length: int,
    default: str | None = None,
    *,
    minimum: int | None = None,
    maximum: int | None = None,
) -> tuple[int, ...]:
    while True:
        raw = ask_text(label, default).replace(",", " ").split()
        if len(raw) != length:
            print(f"Please enter exactly {length} integers.")
            continue
        try:
            values = tuple(int(item) for item in raw)
        except ValueError:
            print(f"Please enter exactly {length} integers.")
            continue
        if minimum is not None and any(value < minimum for value in values):
            print(f"Every value must be >= {minimum}.")
            continue
        if maximum is not None and any(value > maximum for value in values):
            print(f"Every value must be <= {maximum}.")
            continue
        return values


def ask_text_multiline(label: str, default: str | None = None) -> str:
    print(label)
    return ask_text("Input", default)


def ask_yes_no(label: str, default: bool = True) -> bool:
    default_text = "yes" if default else "no"
    prompt = label
    lowered = label.lower()
    if "yes/no" not in lowered and "yes or no" not in lowered and "yes 或 no" not in label:
        prompt = f"{label} yes/no"
    while True:
        value = ask_text(prompt, default_text).lower()
        if value in {"y", "yes"}:
            return True
        if value in {"n", "no"}:
            return False
        print("Please enter yes or no.")


def pause() -> None:
    read_input("\nPress Enter to continue...")
