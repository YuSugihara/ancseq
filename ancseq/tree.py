"""Iterative Newick tree parsing and internal-node bipartition verification for ancseq."""

from __future__ import annotations

import re

_NEWICK_COMMENT_RE = re.compile(r"\[[^\]]*\]")
_NEWICK_BRLEN_RE = re.compile(r":[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def _strip_comments_and_lengths(newick_text: str) -> str:
    """Strip Newick comments, branch lengths, and whitespace for fast topology+label comparison."""
    cleaned = _NEWICK_COMMENT_RE.sub("", newick_text)
    cleaned = _NEWICK_BRLEN_RE.sub("", cleaned)
    return "".join(cleaned.split())


def parse_newick_node_partitions(newick_text: str):
    """Iteratively parse a Newick string and return {internal_node_label: leaf_component_partition}.

    Validates that the entire Newick string is consumed (rejecting trailing garbage or extra ')')
    and that at least one internal node carries a label.
    """
    text = _NEWICK_COMMENT_RE.sub("", newick_text).strip()
    if not text:
        raise ValueError("Empty Newick treefile.")

    class _Node:
        __slots__ = ("label", "children")

        def __init__(self, label: str = ""):
            self.label = label
            self.children: list[_Node] = []

    idx = 0
    n = len(text)

    def skip_ws():
        nonlocal idx
        while idx < n and text[idx].isspace():
            idx += 1

    def read_label() -> str:
        nonlocal idx
        skip_ws()
        if idx < n and text[idx] == "'":
            idx += 1
            chars = []
            while idx < n:
                if text[idx] == "'" and idx + 1 < n and text[idx + 1] == "'":
                    chars.append("'")
                    idx += 2
                elif text[idx] == "'":
                    idx += 1
                    return "".join(chars)
                else:
                    chars.append(text[idx])
                    idx += 1
            raise ValueError("Malformed Newick tree: unterminated quoted label.")
        start = idx
        while idx < n and text[idx] not in ":,();":
            idx += 1
        return text[start:idx].strip()

    def skip_branch_length():
        nonlocal idx
        skip_ws()
        if idx < n and text[idx] == ":":
            idx += 1
            while idx < n and text[idx] not in ",();":
                idx += 1

    # Iterative construction using an explicit parent stack.
    stack: list[_Node] = []
    root: _Node | None = None
    expect_child = True

    while idx < n:
        skip_ws()
        if idx >= n:
            break
        ch = text[idx]
        if ch == ";":
            idx += 1
            skip_ws()
            if idx != n:
                raise ValueError("Malformed Newick tree: unexpected trailing characters after ';'.")
            break

        if expect_child:
            if ch == "(":
                node = _Node()
                stack.append(node)
                idx += 1
                expect_child = True
            else:
                label = read_label()
                skip_branch_length()
                leaf = _Node(label)
                if stack:
                    stack[-1].children.append(leaf)
                    expect_child = False
                else:
                    root = leaf
                    expect_child = False
        else:
            if ch == ",":
                if not stack:
                    raise ValueError("Malformed Newick tree: unexpected ',' outside parentheses.")
                idx += 1
                expect_child = True
            elif ch == ")":
                if not stack:
                    raise ValueError("Malformed Newick tree: unmatched ')'.")
                idx += 1
                node = stack.pop()
                node.label = read_label()
                skip_branch_length()
                if stack:
                    stack[-1].children.append(node)
                else:
                    root = node
                expect_child = False
            else:
                raise ValueError(f"Malformed Newick tree: unexpected character '{ch}' at index {idx}.")

    if stack or root is None:
        raise ValueError("Malformed Newick tree: unmatched '(' or empty tree.")
    skip_ws()
    if idx != n:
        raise ValueError("Malformed Newick tree: unexpected trailing characters.")

    # Iterative post-order traversal to collect leaf sets without hitting Python recursion limits.
    postorder: list[_Node] = []
    visit_stack: list[tuple[_Node, bool]] = [(root, False)]
    while visit_stack:
        node, expanded = visit_stack.pop()
        if expanded or not node.children:
            postorder.append(node)
        else:
            visit_stack.append((node, True))
            for child in reversed(node.children):
                visit_stack.append((child, False))

    leaf_sets: dict[int, frozenset[str]] = {}
    for node in postorder:
        if not node.children:
            leaf_sets[id(node)] = frozenset([node.label]) if node.label else frozenset()
        else:
            combined: set[str] = set()
            for child in node.children:
                combined.update(leaf_sets[id(child)])
            leaf_sets[id(node)] = frozenset(combined)

    all_leaves = leaf_sets[id(root)]
    partitions: dict[str, frozenset[frozenset[str]]] = {}
    for node in postorder:
        if node.children and node.label:
            comps = [leaf_sets[id(ch)] for ch in node.children if leaf_sets[id(ch)]]
            rest = all_leaves - leaf_sets[id(node)]
            if rest:
                comps.append(rest)
            partitions[node.label] = frozenset(comps)

    if not partitions:
        raise ValueError("Newick tree contains no labeled internal nodes.")
    return partitions


def verify_tree_node_correspondence(
    tree_path_10: str,
    tree_path_20: str,
    expected_nodes: set[str] | None = None,
) -> None:
    """Ensure ASR treefile (10_asr) and binary INDEL treefile (20_indels) share identical node splits."""
    with open(tree_path_10, encoding="utf-8") as f10, open(
        tree_path_20, encoding="utf-8"
    ) as f20:
        text_10 = f10.read()
        text_20 = f20.read()

    # Fast path: if topologies + labels are identical after stripping branch lengths & comments,
    # still verify internal labels exist (and match expected_nodes if provided) without building sets.
    norm_10 = _strip_comments_and_lengths(text_10)
    norm_20 = _strip_comments_and_lengths(text_20)
    if norm_10 and norm_10 == norm_20:
        labels = set(re.findall(r"\)([^,:();'\s]+)", norm_10))
        if labels and (expected_nodes is None or labels == expected_nodes):
            return

    part_10 = parse_newick_node_partitions(text_10)
    part_20 = parse_newick_node_partitions(text_20)

    if expected_nodes is not None and set(part_10.keys()) != expected_nodes:
        raise ValueError(
            "Internal node labels in ASR treefile do not match node names in '.state' "
            f"({len(part_10)} vs {len(expected_nodes)} nodes)."
        )
    if set(part_10.keys()) != set(part_20.keys()):
        raise ValueError(
            "Internal node labels differ between ASR tree and INDEL binary tree "
            f"({len(part_10)} vs {len(part_20)} nodes). This can happen with non-reversible models (e.g. UNREST)."
        )
    for node_id, split_10 in part_10.items():
        if part_20.get(node_id) != split_10:
            raise ValueError(
                f"Internal node '{node_id}' corresponds to different clade partitions in "
                "10_asr and 20_indels treefiles."
            )
