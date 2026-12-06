"""Nexus files with a trees block, as MrBayes and BEAST write them, read as the earlier HAMMOND reads them.

Only the trees block is read; the other blocks are walked over, statement by statement. Inside the
block, `translate` gives the name of every number a tree uses, and each `tree` (or `utree`)
statement holds one Newick tree, which the Newick reader reads.
"""

from __future__ import annotations

from . import text as rules
from .newick import NewickError, Tree, _comment_end, _error, _parse_range, _quoted_word, _skip_blanks

_PUNCTUATION = ",;=()"


def is_nexus(text: str) -> bool:
    """A Nexus file begins with #NEXUS, in any case."""
    start = rules.trim_start(text)[:6]
    return start.isascii() and start.upper() == "#NEXUS"


class _Word:
    __slots__ = ("text", "start", "quoted")

    def __init__(self, text, start, quoted):
        self.text, self.start, self.quoted = text, start, quoted

    def is_(self, keyword: str) -> bool:
        return not self.quoted and self.text.lower() == keyword and self.text.isascii()


def _next_word(text: str, at: int):
    i = _skip_blanks(text, at, len(text))
    if i >= len(text):
        return None, i
    start = i
    if text[i] == "'":
        found = _quoted_word(text, i, len(text))
        if found is None:
            raise _error(text, i, "a quoted name is not closed")
        word, stop = found
        return _Word(word, start, True), stop
    if text[i] in _PUNCTUATION:
        return _Word(text[i], start, False), i + 1
    while i < len(text) and text[i] not in rules.ASCII_WHITESPACE and text[i] not in _PUNCTUATION and text[i] not in "'[":
        i += 1
    return _Word(text[start:i], start, False), i


def _statement_end(text: str, start: int) -> int:
    i = start
    while i < len(text):
        c = text[i]
        if c == ";":
            return i
        if c == "[":
            i = _comment_end(text, i, len(text))
        elif c == "'":
            found = _quoted_word(text, i, len(text))
            if found is None:
                raise _error(text, i, "a quoted name is not closed")
            i = found[1]
        else:
            i += 1
    raise _error(text, start, "a statement has no ';'")


def parse(text: str) -> list[tuple[Tree, int]]:
    """Every tree of the trees block, each with the place where its statement begins."""
    at = 0
    previous_was_begin = False
    while True:
        word, at = _next_word(text, at)
        if word is None:
            raise _error(text, len(text), "the Nexus file holds no trees block")
        if previous_was_begin and word.is_("trees"):
            at = _statement_end(text, at) + 1
            break
        previous_was_begin = word.is_("begin")
    names: dict[str, tuple[str, bool]] = {}
    trees = []
    while True:
        word, at = _next_word(text, at)
        if word is None:
            raise _error(text, at, "the trees block does not end")
        if word.is_("end") or word.is_("endblock"):
            block_end = word.start
            break
        if word.text == ";":
            continue
        if word.is_("translate"):
            while True:
                key, at = _next_word(text, at)
                if key is None:
                    raise _error(text, at, "a translate statement does not end")
                if key.text == ";":
                    break
                if key.text == ",":
                    continue
                value, at = _next_word(text, at)
                if value is None:
                    raise _error(text, at, "a translate statement does not end")
                names[key.text] = (value.text, value.quoted)
        elif word.is_("tree") or word.is_("utree"):
            while True:
                part, at = _next_word(text, at)
                if part is None or part.text == ";":
                    raise _error(text, word.start if part is None else part.start, "a tree statement has no '='")
                if part.text == "=":
                    break
            stop = _statement_end(text, at)
            trees.append((_parse_range(text, at, stop + 1), word.start))
            at = stop + 1
        else:
            at = _statement_end(text, at) + 1
    if not trees:
        raise _error(text, block_end, "the trees block of the Nexus file holds no tree")
    if names:
        for tree, _ in trees:
            for leaf in tree.leaves():
                if leaf.name in names:
                    leaf.name, leaf.quoted = names[leaf.name]
    return trees


__all__ = ["is_nexus", "parse", "NewickError"]
