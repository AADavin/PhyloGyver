"""The completeness table HAMMOND reads, from a file of missing fractions."""

from __future__ import annotations

from . import text as rules
from .numbers import natural_sorted


class CompletenessError(ValueError):
    pass


def read_missing(path) -> dict[str, float]:
    """Lines `genome:fraction` (CheckM's missing fraction, from 0 to 1). Blank lines are skipped."""
    found: dict[str, float] = {}
    with open(path, encoding="utf-8") as handle:
        for number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            genome, colon, value = line.rpartition(":")
            if not colon or not genome:
                raise CompletenessError(f"{path}, line {number}: expected genome:fraction, not '{line}'")
            try:
                fraction = float(value)
            except ValueError:
                raise CompletenessError(f"{path}, line {number}: '{value}' is not a number") from None
            if not 0.0 <= fraction <= 1.0:
                raise CompletenessError(f"{path}, line {number}: a missing fraction is between 0 and 1, not {value}")
            if genome in found:
                raise CompletenessError(f"{path}, line {number}: {genome} is given twice")
            found[genome] = fraction
    return found


def table(missing: dict[str, float], genomes: list[str] | None = None) -> tuple[list[tuple[str, float]], list[str]]:
    """The rows (genome, completeness = 1 - missing), and the genomes asked for that have no
    fraction. With `genomes`, the rows follow them in natural order; otherwise the file's order."""
    if genomes is None:
        names = list(missing)
        absent = []
    else:
        names = [g for g in natural_sorted(genomes) if g in missing]
        absent = [g for g in natural_sorted(genomes) if g not in missing]
    return [(name, 1.0 - missing[name]) for name in names], absent


def write(rows, path, decimals: int = 6) -> None:
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write("genome\tcompleteness\n")
        for genome, value in rows:
            handle.write(f"{genome}\t{value:.{decimals}f}\n")


def write_missing(missing: dict[str, float], genomes: list[str], path, texts: dict[str, str] | None = None) -> None:
    """The missing fractions of `genomes`, natural order, as lines genome:fraction."""
    with open(path, "w", encoding="utf-8", newline="") as handle:
        for genome in natural_sorted(genomes):
            if genome in missing:
                value = texts[genome] if texts and genome in texts else repr(missing[genome])
                handle.write(f"{genome}:{value}\n")


def read_missing_texts(path) -> dict[str, str]:
    """The fractions as the file wrote them, so a copy keeps their digits."""
    texts = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line:
                genome, _, value = line.rpartition(":")
                texts[genome] = value
    return texts


def check_for_hammond(missing: dict[str, float], texts: dict[str, str], genomes) -> None:
    """Refuses a missing fraction of `genomes` that HAMMOND would refuse in its file of missing
    fractions: a fraction of 1 (HAMMOND reads one below 1), a fraction Rust does not read as a
    number, and a genome whose name holds a colon (HAMMOND splits a line at its first colon)."""
    for genome in natural_sorted(genomes):
        if genome not in missing:
            continue
        if ":" in genome:
            raise CompletenessError(f"genome {genome} holds a colon; HAMMOND reads genome:fraction up to the first colon")
        if missing[genome] >= 1.0:
            raise CompletenessError(f"genome {genome} has a missing fraction of 1; HAMMOND reads a missing fraction below 1")
        if rules.parse_f64(rules.trim(texts.get(genome, repr(missing[genome])))) is None:
            raise CompletenessError(f"HAMMOND does not read the missing fraction of genome {genome}, "
                                    f"'{texts[genome]}', as a number")
