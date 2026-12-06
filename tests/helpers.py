"""Small inputs shared by the tests."""

from phylogyver import newick, summary


def ale_text(trees_text: str) -> str:
    """The .ale file ALE's ALEobserve would write for a sample of binary unrooted trees, built from
    the summary of the trees: the counts of every side of every edge, their summed lengths and
    their splits. The whole tree is no set of an .ale file."""
    s = summary.of_trees(newick.parse_many(trees_text))
    n = len(s.genes)
    whole = len(s.sets) - 1
    ids = {}
    for k, members in enumerate(s.sets[:whole]):
        ids[k] = members[0] + 1 if len(members) == 1 else None
    next_id = n + 1
    for k in range(whole):
        if ids[k] is None:
            ids[k] = next_id
            next_id += 1
    lines = ["#constructor_string", newick.write(newick.parse_many(trees_text)[0], decimals=None),
             "#observations", str(s.trees), "#Bip_counts"]
    for k, members in enumerate(s.sets[:whole]):
        if len(members) > 1:
            lines.append(f"{ids[k]}\t{s.counts[k].trees:g}")
    lines.append("#Bip_bls")
    for k in range(whole):
        lines.append(f"{ids[k]}\t{s.counts[k].mean * s.counts[k].with_length!r}")
    lines.append("#Dip_counts")
    for k in range(whole):
        for (a, b), times in s.shown[k]:
            lines.append(f"{ids[k]}\t{ids[a]}\t{ids[b]}\t{times:g}")
    lines += ["#last_leafset_id", str(next_id - 1), "#leaf-id"]
    lines += [f"{name}\t{g + 1}" for g, name in enumerate(s.genes)]
    lines.append("#set-id")
    for k, members in enumerate(s.sets[:whole]):
        lines.append(f"{ids[k]}\t:\t" + "\t".join(str(g + 1) for g in members))
    lines.append("#END")
    return "\n".join(lines) + "\n"


def written(s: summary.Summary, family: str = "fam") -> str:
    """The text of a summary, written with the name of its family as every summary is."""
    s.family = family
    return s.to_text()
