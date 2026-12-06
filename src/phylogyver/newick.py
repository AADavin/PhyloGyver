"""Newick trees: reading, walking, pruning and writing, without recursion so that deep trees work.

The reader takes what tree programs write: quoted names, comments in square brackets (skipped),
supports on internal nodes, and lengths in any form a number can take. It follows the reader of
the earlier HAMMOND, so that a gene tree reads to the same genes, lengths
and shape.
"""

from __future__ import annotations

import math

from . import text as rules


class NewickError(ValueError):
    pass


class Node:
    __slots__ = ("name", "quoted", "support", "length", "length_text", "children", "parent")

    def __init__(self, parent: "Node | None" = None):
        self.name = ""
        self.quoted = False
        self.support: str | None = None
        self.length: float | None = None
        # the length as the file wrote it, so that a tree written back keeps its digits
        self.length_text: str | None = None
        self.children: list[Node] = []
        self.parent = parent

    def is_leaf(self) -> bool:
        return not self.children

    def __repr__(self):
        return f"Node({self.name!r}, {len(self.children)} children, length={self.length})"


class Tree:
    __slots__ = ("root", "weight")

    def __init__(self, root: Node, weight: float | None = None):
        self.root = root
        self.weight = weight

    def postorder(self) -> list[Node]:
        """Every node, children before parents, left to right; the root last."""
        order = []
        stack = [(self.root, False)]
        while stack:
            node, expanded = stack.pop()
            if expanded:
                order.append(node)
            else:
                stack.append((node, True))
                stack.extend((child, False) for child in reversed(node.children))
        return order

    def preorder(self) -> list[Node]:
        order = []
        stack = [self.root]
        while stack:
            node = stack.pop()
            order.append(node)
            stack.extend(reversed(node.children))
        return order

    def leaves(self) -> list[Node]:
        """The leaves, left to right."""
        return [node for node in self.postorder() if not node.children]

    def leaf_names(self) -> list[str]:
        return [node.name for node in self.leaves()]

    def suppress_unary(self) -> None:
        """Merges every node with one child into that child, adding their lengths.

        A length that one of the two lacks counts as 0; the merged branch has no length only
        when neither had one (as the earlier HAMMOND merges them).
        """
        for node in self.postorder():
            if len(node.children) != 1:
                continue
            child = node.children[0]
            above, below = node.length, child.length
            if above is not None or below is not None:
                child.length = (above if above is not None else 0.0) + (below if below is not None else 0.0)
                child.length_text = None
            parent = node.parent
            child.parent = parent
            if parent is None:
                self.root = child
            else:
                parent.children = [child if slot is node else slot for slot in parent.children]

    def keep_leaves(self, keep) -> "Tree | None":
        """A copy pruned to the leaves `keep(node)` says yes to. A node left with one child is
        merged into it, lengths added. `None` when no leaf is kept."""
        kept: dict[int, bool] = {}
        for node in self.postorder():
            if node.children:
                kept[id(node)] = any(kept[id(child)] for child in node.children)
            else:
                kept[id(node)] = bool(keep(node))
        if not kept[id(self.root)]:
            return None
        copies: dict[int, Node] = {}
        for node in self.preorder():
            if not kept[id(node)]:
                continue
            copy = Node()
            copy.name, copy.quoted, copy.support = node.name, node.quoted, node.support
            copy.length, copy.length_text = node.length, node.length_text
            if node.parent is not None:
                parent = copies[id(node.parent)]
                copy.parent = parent
                parent.children.append(copy)
            copies[id(node)] = copy
        pruned = Tree(copies[id(self.root)], self.weight)
        pruned.suppress_unary()
        return pruned


# ---------------------------------------------------------------------------------------------
# reading

# the characters that end a name or a length: ASCII whitespace (not the vertical tab) and punctuation
_ENDS_WORD = set(map(ord, rules.ASCII_WHITESPACE + "(),:;[]'"))


def _place(text: str, at: int) -> str:
    at = min(at, len(text))
    before = text[:at]
    line = before.count("\n") + 1
    start = before.rfind("\n") + 1
    return f"line {line}, character {at - start + 1}"


def _error(text: str, at: int, message: str) -> NewickError:
    return NewickError(f"{_place(text, at)}: {message}")


def reads_as_support(word: str) -> bool:
    """A label of an internal node is a support when it holds a digit and only digits and . - + /."""
    return any(c in "0123456789" for c in word) and all(c in "0123456789.-+/" for c in word)


def _content_start(text: str) -> int:
    """Where the trees start: after blank lines and lines that begin with '#'."""
    i = 0
    n = len(text)
    while True:
        start = i
        while start < n and text[start] in rules.ASCII_WHITESPACE:
            start += 1
        if start == n or text[start] != "#":
            return start
        k = text.find("\n", start)
        i = n if k < 0 else k + 1


def _word_end(text: str, i: int, end: int) -> int:
    while i < end and ord(text[i]) not in _ENDS_WORD:
        i += 1
    return i


def _comment_end(text: str, open_: int, end: int) -> int:
    close = text.find("]", open_ + 1, end)
    if close < 0:
        raise _error(text, open_, "a comment is not closed")
    return close + 1


def _skip_blanks(text: str, i: int, end: int) -> int:
    while True:
        while i < end and text[i] in rules.ASCII_WHITESPACE:
            i += 1
        if i < end and text[i] == "[":
            i = _comment_end(text, i, end)
        else:
            return i


def _quoted_word(text: str, open_: int, end: int):
    word = []
    i = open_ + 1
    while i < end:
        if text[i] == "'":
            if i + 1 < end and text[i + 1] == "'":
                word.append("'")
                i += 2
                continue
            return "".join(word), i + 1
        word.append(text[i])
        i += 1
    return None


def _read_weight(word: str):
    word = rules.trim(word)
    if "/" in word:
        top, bottom = word.split("/", 1)
        top, bottom = rules.parse_f64(rules.trim(top)), rules.parse_f64(rules.trim(bottom))
        if top is None or bottom is None:
            return None
        if bottom == 0.0:
            return None
        weight = top / bottom
    else:
        weight = rules.parse_f64(word)
        if weight is None:
            return None
    return weight if math.isfinite(weight) and weight > 0 else None


def _set_name(node: Node, name: str, quoted: bool, text: str, at: int):
    if node.name or node.quoted:
        raise _error(text, at, f"a node has two names, '{node.name}' and '{name}'")
    node.name = name
    node.quoted = quoted


def _parse_range(text: str, start: int, end: int) -> Tree:
    root = Node()
    tree = Tree(root)
    node = root
    i = start
    seen = closed = False
    while i < end:
        c = text[i]
        if c in rules.ASCII_WHITESPACE:
            i += 1
            continue
        if c == "[":
            stop = _comment_end(text, i, end)
            inside = text[i + 1 : stop - 1]
            word = None
            if not seen:
                if inside.startswith("&W "):
                    word = inside[3:]
                elif inside.startswith("&w "):
                    word = inside[3:]
            if word is not None:
                weight = _read_weight(word)
                if weight is None:
                    raise _error(text, i, f"the weight of a tree must be a number above 0, not '{rules.trim(word)}'")
                if tree.weight is not None:
                    raise _error(text, i, "a tree has two weights")
                tree.weight = weight
                i = stop
                continue
            if inside.startswith("&support=") and node.children and reads_as_support(inside[9:]):
                if node.support is not None:
                    raise _error(text, i, "a node has two supports")
                node.support = inside[9:]
            i = stop
            continue
        if c == ";":
            if text[i + 1 : end].strip(rules.ASCII_WHITESPACE):
                raise _error(text, i + 1, "the text holds more than one tree")
            closed = True
            break
        seen = True
        if c == "(":
            child = Node(node)
            node.children.append(child)
            node = child
            i += 1
        elif c == ",":
            parent = node.parent
            if parent is None:
                raise _error(text, i, "the parentheses of the Newick tree are not balanced")
            child = Node(parent)
            parent.children.append(child)
            node = child
            i += 1
        elif c == ")":
            if node.parent is None:
                raise _error(text, i, "the parentheses of the Newick tree are not balanced")
            node = node.parent
            i += 1
        elif c == "]":
            raise _error(text, i, "a ']' closes no comment")
        elif c == ":":
            at = _skip_blanks(text, i + 1, end)
            stop = _word_end(text, at, end)
            word = text[at:stop]
            length = rules.parse_f64(word)
            if length is None:
                raise _error(text, at, f"could not read the branch length '{word}'")
            if not math.isfinite(length):
                raise _error(text, at, f"a branch length must be a finite number, not '{word}'")
            if node.length is not None:
                raise _error(text, i, "a node has two branch lengths")
            node.length = length
            node.length_text = word
            i = stop
        elif c == "'":
            found = _quoted_word(text, i, end)
            if found is None:
                raise _error(text, i, "a quoted name is not closed")
            name, stop = found
            _set_name(node, name, True, text, i)
            i = stop
        else:
            stop = _word_end(text, i, end)
            word = text[i:stop]
            if node.children and reads_as_support(word):
                if node.support is not None:
                    raise _error(text, i, "a node has two supports")
                node.support = word
            else:
                _set_name(node, word, False, text, i)
            i = stop
    if not seen:
        raise _error(text, start, "the text holds no tree")
    if not closed:
        raise _error(text, start, "the last tree of the text has no ';'")
    if node is not root:
        raise _error(text, max(end - 1, 0), "the parentheses of the Newick tree are not balanced")
    return tree


def parse(text: str) -> Tree:
    """Reads exactly one Newick tree: the text after its ';' may hold whitespace only."""
    return _parse_range(text, _content_start(text), len(text))


def parse_tree(text: str) -> Tree:
    """Reads exactly one tree, Newick or Nexus."""
    from . import nexus

    if not nexus.is_nexus(text):
        return parse(text)
    trees = nexus.parse(text)
    if len(trees) > 1:
        raise _error(text, trees[1][1], "the text holds more than one tree")
    return trees[0][0]


def parse_sample(text: str) -> list[Tree]:
    """Reads every tree of a Newick or Nexus text, in the order of the text."""
    from . import nexus

    if nexus.is_nexus(text):
        return [tree for tree, _ in nexus.parse(text)]
    return parse_many(text)


def parse_many(text: str) -> list[Tree]:
    """Reads every tree of a text, one per ';'. A ';' inside quotes or a comment ends no tree."""
    start = _content_start(text)
    trees = []
    quoted = commented = False
    i = start
    n = len(text)
    while i < n:
        c = text[i]
        if c == "'" and not commented:
            if quoted and i + 1 < n and text[i + 1] == "'":
                i += 1
            else:
                quoted = not quoted
        elif c == "[" and not quoted:
            commented = True
        elif c == "]" and commented:
            commented = False
        elif c == ";" and not quoted and not commented:
            trees.append(_parse_range(text, start, i + 1))
            start = i + 1
        i += 1
    if text[start:].strip(rules.UNICODE_WHITESPACE):
        raise _error(text, start, "the last tree of the text has no ';'")
    if not trees:
        raise _error(text, start, "the text holds no tree")
    return trees


def read(path) -> Tree:
    """Reads the one tree of a Newick or Nexus file; an error names the file."""
    try:
        with open(path, encoding="utf-8", newline="") as handle:
            text = handle.read()
    except UnicodeDecodeError as error:
        raise NewickError(f"{path}: the file is not UTF-8 text ({error.reason})") from None
    try:
        return parse_tree(text)
    except NewickError as error:
        raise NewickError(f"{path}: {error}") from None


# ---------------------------------------------------------------------------------------------
# writing

_PUNCTUATION = set(" \t\n\r(),:;[]'")


def _name_for_newick(name: str, quoted: bool) -> str:
    if not quoted and not any(c in _PUNCTUATION for c in name):
        return name
    return "'" + name.replace("'", "''") + "'"


def write(tree: Tree, decimals: int | None = 6, internal_names: bool = True) -> str:
    """The tree on one line, ending with ';'.

    `decimals` writes every length with that many decimals, as `f"{length:.6f}"` does; `None`
    writes each length as the file gave it, and a length that a merge computed with the fewest
    digits that read back to it. The root's length is written only when it is not 0.
    """

    def length_of(node: Node) -> str:
        if node.length is None:
            return ""
        if node is tree.root and node.length == 0:
            return ""
        if decimals is not None:
            return f":{node.length:.{decimals}f}"
        if node.length_text is not None:
            return ":" + node.length_text
        return ":" + repr(node.length)

    out = []
    comma = object()
    stack = [(tree.root, False)]
    while stack:
        node, opened = stack.pop()
        if node is comma:
            out.append(",")
            continue
        if node.children and not opened:
            out.append("(")
            stack.append((node, True))
            for k in range(len(node.children) - 1, -1, -1):
                stack.append((node.children[k], False))
                if k > 0:
                    stack.append((comma, False))
            continue
        if node.children:
            out.append(")")
            if internal_names and node.name:
                out.append(_name_for_newick(node.name, node.quoted))
        else:
            out.append(_name_for_newick(node.name, node.quoted))
        out.append(length_of(node))
    out.append(";")
    return "".join(out)
