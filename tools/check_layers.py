#!/usr/bin/env python3
"""The layering of include/algebraical/, checked header by header.

Each directory has a rank, low to high; a header may include only headers of its own rank or below:

    core                    errors, stop flags, the random generator, the freeze helpers
    integer                 the multiprecision integers
    rational, ntheory       the rationals; the number theory over the integers
    field, real             the finite fields and residues; the binary floats, their functions and balls
    matrix, poly            the matrices and the polynomials: one rank, since each uses the other (the
                            characteristic polynomial is a polynomial, the factorisation over Z takes a lattice
                            reduction), so that only headers order them
    (top level)             algebraical.hpp, which includes every layer

Within a rank, and so across matrix and poly, the order is that of the headers: their include graph must have no
cycle, which this check proves by ordering them (a cycle is printed when there is one). Run from the repository:

    python3 tools/check_layers.py [include/algebraical]
"""
import pathlib
import re
import sys

RANK = {"core": 0, "integer": 1, "rational": 2, "ntheory": 2, "field": 3, "real": 3, "matrix": 4, "poly": 4, "": 5}
INCLUDE = re.compile(r'^\s*#\s*include\s+([<"])([^>"]+)[>"]')


def layer(header):
    """The directory of a header relative to include/algebraical ("" at the top level)."""
    return header.split("/")[0] if "/" in header else ""


def includes(root, path):
    """The library's headers that `path` includes, relative to `root`."""
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        m = INCLUDE.match(line)
        if m is None:
            continue
        name = m.group(2)
        if name.startswith("algebraical/"):
            out.append(name[len("algebraical/"):])
        elif m.group(1) == '"':
            out.append((path.parent / name).resolve().relative_to(root.resolve()).as_posix())
    return out


def ordered(graph):
    """The headers, each after those it includes, or a cycle: (order, None) or (None, cycle)."""
    order, state = [], {}
    for start in sorted(graph):
        if start in state:
            continue
        stack = [(start, iter(sorted(graph[start])))]
        state[start] = "open"
        while stack:
            node, rest = stack[-1]
            following = next(rest, None)
            if following is None:
                stack.pop()
                state[node] = "done"
                order.append(node)
            elif state.get(following) == "open":
                path = [n for n, _ in stack]
                return None, path[path.index(following):] + [following]
            elif following not in state:
                state[following] = "open"
                stack.append((following, iter(sorted(graph.get(following, ())))))
    return order, None


def main():
    root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "include/algebraical")
    headers = sorted(p.relative_to(root).as_posix() for p in root.rglob("*.hpp"))
    if not headers:
        print(f"check-layers: FAIL, no header under {root}")
        return 1
    graph, failures = {}, []
    for header in headers:
        if layer(header) not in RANK:
            failures.append(f"{header}: its directory has no rank in tools/check_layers.py")
            continue
        graph[header] = set()
        for target in includes(root, root / header):
            if target not in headers:
                failures.append(f"{header}: includes {target}, which is not a header of the library")
            elif RANK.get(layer(target), 99) > RANK[layer(header)]:
                failures.append(f"{header}: includes {target}, of a higher layer")
            else:
                graph[header].add(target)
    order, cycle = ordered(graph)
    if cycle is not None:
        failures.append("a cycle of includes: " + " -> ".join(cycle))
    for failure in failures:
        print(f"check-layers: {failure}")
    if failures:
        return 1
    edges = sum(len(t) for t in graph.values())
    print(f"check-layers: {len(headers)} headers and {edges} includes, in layer order and without a cycle")
    return 0


if __name__ == "__main__":
    sys.exit(main())
