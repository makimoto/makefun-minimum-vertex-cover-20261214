"""Exact minimum vertex cover on graphs with up to 40 vertices.

The batch (T graphs, N <= 40) is read from the single file in the input
directory (MAKEFUN_INPUT_DIR, fallback /input) and each graph's minimum
vertex cover size is written to <stem>.out in the output directory
(MAKEFUN_OUTPUT_DIR, fallback /output).

Method: min vertex cover = N - max independent set.  Each graph is split
into connected components; degree 0/1 stripping and degree-2 folding
reduce a component before branch-and-bound on bitmask adjacency.  The
bound is a greedy clique cover of the remaining graph (triangles first;
the grouping is reused by the expansion), backed by a matching bound.
Cubic components go through a cap-bounded branch returning
min(cap, optimum).  All bounds are exact, so results are optima.
"""

import os
import sys


# Each one-bit mask is indexed by its bit_length().
BIT = [0] + [1 << i for i in range(40)]
UNCAPPED = 41


def expand(vertices, best, adj, allowed, groups, bit=BIT):
    """Return max(best, maximum independent set size)."""
    if not best:
        best = 1  # All calls have at least one candidate.
    left = vertices
    budget = best
    if groups:
        intact = []
        for group in groups:
            if vertices & group == group:
                left ^= group
                intact.append(group)
                budget -= 1
                if not budget:
                    break
        groups = intact

    while left:
        # An independent set uses at most one vertex per peeled clique.
        if groups is None:
            # The component was triangle-free. Peel a matching and
            # singletons directly (bit[0] is zero for a missing partner).
            while budget:
                v = left.bit_length()
                w = (left & adj[v]).bit_length()
                left ^= bit[v] | bit[w]
                if not left:
                    return best
                budget -= 1
        else:
            while budget:
                v = left.bit_length()
                pool = left & adj[v]
                left ^= bit[v]
                while pool:
                    v = pool.bit_length()
                    left ^= bit[v]
                    pool &= adj[v]
                if not left:
                    return best
                budget -= 1

        # Every improvement uses some unpeeled vertex. Partition by the
        # first such vertex, retaining the peeled ones as extensions.
        v = left.bit_length()
        left ^= bit[v]
        vertices ^= bit[v]
        rest = vertices & allowed[v]
        if rest.bit_count() >= best:
            value = 1 + expand(rest, best - 1, adj, allowed, groups)
            budget = value - best
            best = value
    return best


def independence(s, adj, bit=BIT):
    allowed = [s & ~(row | b) for row, b in zip(adj, bit)]
    t = s
    high = 0
    while t:
        t &= allowed[t.bit_length()]
        high += 1
    t = s
    low = 0
    while t:
        t &= allowed[(t & -t).bit_length()]
        low += 1
    best = max(high, low)

    # Give triangles priority over pairs. Save disjoint cliques for reuse
    # in descendants. Skip this extra ordering work at extreme seed sizes.
    if not 2 * best < s.bit_count() <= 5 * best:
        return expand(s, best, adj, allowed, ())
    groups = []
    t = s
    while t:
        v = t.bit_length()
        t ^= bit[v]
        pool = t & adj[v]
        while pool:
            w = pool.bit_length()
            pool ^= bit[w]
            common = pool & adj[w]
            if common:
                clique = bit[w]
                while common:
                    u = common.bit_length()
                    clique |= bit[u]
                    common &= adj[u]
                groups.append(bit[v] | clique)
                t ^= clique
                break
    # Only an exhaustive scan with no hits proves triangle-freeness.
    return expand(s, best, adj, allowed, groups or None)


def cover(s, adj, cap=UNCAPPED, bit=BIT):
    """Return min(cap, minimum cover size). Only live bits count."""
    cost = 0
    scan = s
    while scan:
        v = scan.bit_length()
        scan ^= bit[v]
        nb = s & adj[v]
        degree = nb.bit_count()
        if degree > 2:
            continue
        s ^= bit[v]
        if not nb:
            continue
        # Take a leaf's neighbour. For a triangle take both neighbours.
        cost += 1
        a = nb.bit_length()
        s ^= bit[a]
        scan |= adj[a]
        if degree == 2:
            b = (nb ^ bit[a]).bit_length()
            if adj[a] & bit[b]:
                cost += 1
                s ^= bit[b]
                scan |= adj[b]
            else:
                # Fold the nonadjacent neighbours into b. Its selection
                # represents taking both, its omission represents taking v.
                row = adj[a] & s
                adj[b] |= row
                scan |= bit[b]
                while row:
                    w = row.bit_length()
                    row ^= bit[w]
                    adj[w] |= bit[b]
        scan &= s

    # Disjoint edges each require a different cover vertex.
    if cost >= cap:
        return cap
    if cost + s.bit_count() // 2 >= cap:
        bound = cost
        unmatched = s
        while unmatched:
            v = unmatched.bit_length()
            unmatched ^= bit[v]
            w = (unmatched & adj[v]).bit_length()
            if w:
                unmatched ^= bit[w]
                bound += 1
                if bound >= cap:
                    return cap

    while s and cost < cap:
        active = s
        todo = component = bit[s.bit_length()]
        s ^= component
        maximum = 0
        while todo:
            v = todo.bit_length()
            row = adj[v]
            degree = (row & active).bit_count()
            if degree > maximum:
                maximum = degree
                pivot = v
            new = row & s
            component |= new
            s ^= new
            if not s and maximum > 3 and cap == UNCAPPED:
                break
            todo = (todo ^ bit[v]) | new

        size = component.bit_count()
        # In a cubic component either branch exposes degree-two vertices.
        # Keep folding and branching in its capped descendants.
        if maximum == 3 or cap < UNCAPPED:
            rest = component ^ bit[pivot]
            limit = min(size, cap - cost)
            best = 1 + cover(rest, adj.copy(), limit - 1)
            # Omitting the pivot forces all neighbours. Capping that
            # branch at the first result takes the minimum of the two.
            if best > maximum:
                rest &= ~adj[pivot]
                best = maximum + cover(rest, adj.copy(), best - maximum)
            cost += best
        else:
            cost += size - independence(component, adj)
    return min(cap, cost)


def main(bit=BIT):
    if len(sys.argv) == 1:
        input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
        output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        (name,) = os.listdir(input_dir)
        source = os.path.join(input_dir, name)
        # splitext, not name[:-3]: robust to any input extension (AWS Quick
        # review, 2026-12-14). <id>.in -> <id>.out either way.
        target = os.path.join(output_dir, os.path.splitext(name)[0] + ".out")
    else:
        source, target = sys.argv[1:]

    with open(source, "rb") as f:
        tokens = iter(f.read().split())
    indices = {str(i).encode(): i + 1 for i in range(40)}
    answers = []
    for _ in range(int(next(tokens))):
        n = int(next(tokens))
        m = int(next(tokens))
        if not m:
            answers.append("0")
            continue
        adj = [0] * (n + 1)
        for _ in range(m):
            u = indices[next(tokens)]
            v = indices[next(tokens)]
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        answers.append(str(cover((1 << n) - 1, adj)))

    with open(target, "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
    # This one-shot process has closed both files. Skip interpreter
    # cleanup only on success, after any write or close error could surface.
    os._exit(0)
