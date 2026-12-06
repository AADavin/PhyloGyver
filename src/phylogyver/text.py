"""How text is read: whitespace, lines and numbers, by the rules of the Rust reader whose files
phylogyver reproduces (the earlier HAMMOND).

Python's own rules are looser: `float()` takes `1_0` as 10 and reads digits of other scripts,
`str.split()` and `str.isspace()` take characters as whitespace that Rust does not, and
`str.splitlines()` breaks a line at a lone carriage return. Every reader of phylogyver goes
through the functions here instead.
"""

from __future__ import annotations

import re

# Rust's u8::is_ascii_whitespace: space, tab, line feed, form feed, carriage return. Not the
# vertical tab.
ASCII_WHITESPACE = " \t\n\x0c\r"

# Rust's char::is_whitespace: the Unicode White_Space property. Python's str.isspace() also
# takes the four separators U+001C to U+001F, which are not in it.
UNICODE_WHITESPACE = (
    "\t\n\x0b\x0c\r \x85\xa0          "
    "      　"
)
_PYTHON_ONLY_SPACE = "\x1c\x1d\x1e\x1f"
_SPLIT = re.compile("[" + re.escape(UNICODE_WHITESPACE) + "]+")

# Rust's f64::from_str: an optional sign, then digits with at most one point and an optional
# exponent, or inf, infinity or nan in any case. ASCII only.
_FLOAT = re.compile(
    r"[+-]?(?:(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?|[iI][nN][fF](?:[iI][nN][iI][tT][yY])?|[nN][aA][nN])"
)
_U64 = re.compile(r"\+?[0-9]+")
_U64_MAX = 2**64 - 1


def lines(text: str) -> list[str]:
    """The lines of a text as Rust's str::lines gives them: broken at each line feed, one
    carriage return before it dropped, and no empty last line after a final line feed."""
    parts = text.split("\n")
    if parts and parts[-1] == "":
        parts.pop()
    return [part[:-1] if part.endswith("\r") else part for part in parts]


def has_python_only_space(text: str) -> bool:
    return any(c in text for c in _PYTHON_ONLY_SPACE)


def trim(text: str) -> str:
    """str::trim: Unicode White_Space removed at both ends."""
    return text.strip(UNICODE_WHITESPACE)


def trim_start(text: str) -> str:
    return text.lstrip(UNICODE_WHITESPACE)


def split_whitespace(text: str, fast: bool = False) -> list[str]:
    """str::split_whitespace. `fast` is for a text known to hold none of U+001C to U+001F, where
    Python's own split gives the same words."""
    if fast:
        return text.split()
    return [word for word in _SPLIT.split(text) if word]


def is_f64(word: str) -> bool:
    return _FLOAT.fullmatch(word) is not None


def parse_f64(word: str) -> float | None:
    """The number Rust's f64::from_str reads from `word`, or None where it refuses the word."""
    if _FLOAT.fullmatch(word) is None:
        return None
    return float(word)


def parse_u64(word: str) -> int | None:
    """The whole number Rust's u64::from_str reads, or None."""
    if word.isascii() and word.isdigit():
        value = int(word)
    elif _U64.fullmatch(word):
        value = int(word)
    else:
        return None
    return value if value <= _U64_MAX else None
