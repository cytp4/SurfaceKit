from __future__ import annotations

import re
from itertools import combinations


ELEMENT_RE = re.compile(r"^[A-Z][a-z]?$")


def parse_elements(text: str) -> list[str]:
    """Parse element symbols while preserving first occurrence order."""
    tokens = [t.strip() for t in re.split(r"[\s,;]+", text.strip()) if t.strip()]
    if not tokens:
        raise ValueError("No elements were provided.")
    elements: list[str] = []
    for token in tokens:
        symbol = token[0].upper() + token[1:].lower()
        if not ELEMENT_RE.match(symbol):
            raise ValueError(f"Invalid element symbol: {token}")
        if symbol not in elements:
            elements.append(symbol)
    return elements


def generate_nonempty_subsets(elements: list[str]) -> list[tuple[str, ...]]:
    return [combo for n in range(1, len(elements) + 1) for combo in combinations(elements, n)]


def clean_formula_string(text: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9+\-.]", "", text.strip().replace(" ", ""))
    return cleaned or "UNKNOWN"


def parse_scale_factors(text: str) -> list[float]:
    values = [float(tok) for tok in re.split(r"[\s,;]+", text.strip()) if tok.strip()]
    if not values:
        raise ValueError("No scale factors were provided.")
    deduped: list[float] = []
    seen: set[str] = set()
    for value in values:
        key = f"{value:.8f}"
        if key not in seen:
            deduped.append(value)
            seen.add(key)
    return deduped


def scale_label(value: float, decimals: int = 3) -> str:
    return f"{value:.{decimals}f}"


def parse_layer_spec(text: str) -> list[int]:
    raw = text.strip()
    if not raw:
        raise ValueError("Layer spec cannot be empty.")
    if "-" in raw:
        left, right = raw.split("-", 1)
        start, end = int(left), int(right)
        if start <= 0 or end < start:
            raise ValueError("Layer range must be positive and increasing.")
        return list(range(start, end + 1))
    layers = [int(tok) for tok in re.split(r"[\s,;]+", raw) if tok.strip()]
    if not layers or any(v <= 0 for v in layers):
        raise ValueError("Layer values must be positive integers.")
    return layers


def parse_miller_index(text: str) -> tuple[int, int, int]:
    raw = text.strip().replace(",", " ").replace("(", "").replace(")", "")
    parts = [p for p in raw.split() if p]
    if len(parts) == 1:
        token = parts[0]
        signed = re.findall(r"[+-]?\d", token)
        if len(signed) == 3:
            return tuple(int(x) for x in signed)  # type: ignore[return-value]
    if len(parts) == 3:
        return tuple(int(x) for x in parts)  # type: ignore[return-value]
    raise ValueError(f"Invalid Miller index: {text}")
