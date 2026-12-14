import os

BITS = [1 << i for i in range(40)]


def bound_over(adj, mask, limit):
    """True if a greedy clique partition of mask needs > limit cliques.

    An independent set meets every clique at most once, so the clique
    count bounds alpha(mask); exceeding the limit is all the caller
    needs to know, so the partition stops as soon as it does.
    """
    cliques = 0
    rest = mask
    while rest:
        cliques += 1
        if cliques > limit:
            return True
        low = rest & -rest
        cand = rest & adj[low.bit_length() - 1]
        rest &= ~low
        while cand:
            bit = cand & -cand
            rest &= ~bit
            cand &= adj[bit.bit_length() - 1]
    return False


def alpha_search(adj, mask, cur, best):
    """Exact alpha via branch-and-reduce, improving on incumbent best.

    Reductions, applied until none fires: a vertex of degree at most
    one is taken into the independent set (its neighbour discarded);
    a degree-2 vertex whose neighbours are adjacent is taken (some
    optimum contains it); a degree-2 vertex with non-adjacent
    neighbours a, b is folded -- a, b and it become one vertex joined
    to the neighbours of a and b, and alpha grows by exactly one.
    Otherwise branch on a maximum-degree vertex (take it, dropping
    its closed neighbourhood, or drop it), pruning with the clique
    partition bound.  `cur` counts vertices already committed.
    """
    while True:
        if not mask:
            return best if best > cur else cur
        leaves = 0
        two = -1
        top = -1
        top_deg = -1
        m = mask
        while m:
            bit = m & -m
            v = bit.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d <= 1:
                leaves |= bit
            elif d == 2 and two < 0:
                two = v
            if d > top_deg:
                top_deg, top = d, v
            m ^= bit
        if leaves:
            while leaves:
                bit = leaves & -leaves
                v = bit.bit_length() - 1
                if mask & bit and (adj[v] & mask).bit_count() <= 1:
                    cur += 1
                    mask &= ~bit
                    mask &= ~adj[v]
                leaves ^= bit
            continue
        if two >= 0:
            nb = adj[two] & mask
            a_bit = nb & -nb
            b_bit = nb ^ a_bit
            a = a_bit.bit_length() - 1
            b = b_bit.bit_length() - 1
            if adj[a] & b_bit:
                cur += 1
                mask &= ~BITS[two]
                mask &= ~a_bit
                mask &= ~b_bit
                continue
            # Fold: reuse the degree-2 vertex's index for the merged
            # vertex; only its new neighbours' rows change.
            new_adj = adj[:]
            merged = (adj[a] | adj[b]) & mask
            merged &= ~BITS[two]
            merged &= ~a_bit
            merged &= ~b_bit
            new_adj[two] = merged
            mm = merged
            while mm:
                bit = mm & -mm
                u = bit.bit_length() - 1
                new_adj[u] = (adj[u] | BITS[two]) & ~a_bit & ~b_bit
                mm ^= bit
            mask &= ~a_bit
            mask &= ~b_bit
            return alpha_search(new_adj, mask, cur + 1, best)
        break
    if not bound_over(adj, mask, best - cur):
        return best
    without = mask & ~BITS[top]
    best = alpha_search(adj, without & ~adj[top], cur + 1, best)
    if cur + without.bit_count() > best:
        best = alpha_search(adj, without, cur, best)
    return best


def augment(adj_list, left, seen, match_to, stamp):
    """One Kuhn augmenting-path search from a left vertex."""
    for w in adj_list[left]:
        if seen[w] == stamp:
            continue
        seen[w] = stamp
        other = match_to[w]
        if other < 0 or augment(adj_list, other, seen, match_to, stamp):
            match_to[w] = left
            return True
    return False


def component_alpha(adj, comp):
    """Alpha of one connected component (bitmask), exact."""
    n = comp.bit_count()
    if n == 1:
        return 1
    verts = []
    m = comp
    while m:
        bit = m & -m
        verts.append(bit.bit_length() - 1)
        m ^= bit
    # Two-colour the component.  Bipartite components (trees, grids,
    # crowns, complete bipartite, ...) fall to Koenig's theorem --
    # alpha = n - maximum matching -- far cheaper than branching.
    colour = {verts[0]: 0}
    stack = [verts[0]]
    bipartite = True
    while stack and bipartite:
        v = stack.pop()
        nb = adj[v] & comp
        while nb:
            bit = nb & -nb
            u = bit.bit_length() - 1
            c = colour.get(u)
            if c is None:
                colour[u] = colour[v] ^ 1
                stack.append(u)
            elif c == colour[v]:
                bipartite = False
                break
            nb ^= bit
    if bipartite:
        left = [v for v in verts if colour[v] == 0]
        adj_list = {}
        for v in left:
            lst = []
            nb = adj[v] & comp
            while nb:
                bit = nb & -nb
                lst.append(bit.bit_length() - 1)
                nb ^= bit
            adj_list[v] = lst
        match_to = {v: -1 for v in verts if colour[v] == 1}
        seen = {v: 0 for v in match_to}
        matched = 0
        for i, v in enumerate(left, 1):
            if augment(adj_list, v, seen, match_to, i):
                matched += 1
        return n - matched
    # Greedy independent set (lowest degree first) as the incumbent;
    # on structured dense graphs it meets the clique bound at once.
    order = sorted(verts, key=lambda v: (adj[v] & comp).bit_count())
    rest = comp
    incumbent = 0
    for v in order:
        if rest & BITS[v]:
            incumbent += 1
            rest &= ~BITS[v]
            rest &= ~adj[v]
            if not rest:
                break
    if incumbent == 1:
        return 1
    return alpha_search(adj, comp, 0, incumbent)


def min_vertex_cover(n, adj):
    """Minimum vertex cover size = n - alpha, summed over components."""
    full = (1 << n) - 1
    alpha = 0
    rest = full
    while rest:
        # Flood one connected component by bitmask frontier expansion.
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                bit = f & -f
                nxt |= adj[bit.bit_length() - 1]
                f ^= bit
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        alpha += component_alpha(adj, comp)
    return n - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    pos = 1
    answers = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        seg = nums[pos:pos + 2 * m]
        pos += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        answers.append(str(min_vertex_cover(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
