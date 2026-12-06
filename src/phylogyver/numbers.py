"""Numbers written the way HAMMOND writes them, and names sorted the way people read them."""

import math
import re
from decimal import Decimal


def shortest(x: float) -> str:
    """A float with the fewest digits that read back to it, never in exponent form.

    This is how Rust's `{}` writes an f64, and so how the summaries of HAMMOND hold
    their numbers: 10000.0 is "10000", 1e-05 is "0.00001".
    """
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    text = repr(x)
    if "e" in text or "E" in text:
        return format(Decimal(text), "f")
    if text.endswith(".0"):
        return text[:-2]
    return text


_DIGITS = re.compile(r"(\d+)")


def natural_key(name: str):
    """A key that sorts n2 before n10: the digits of a name are compared as numbers."""
    parts = _DIGITS.split(name)
    return tuple((0, int(part), "") if part.isdigit() else (1, 0, part) for part in parts if part != "")


def natural_sorted(names):
    return sorted(names, key=natural_key)
