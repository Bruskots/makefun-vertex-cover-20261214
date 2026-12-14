"""Local stress + timing harness (not used by the entry itself)."""
import itertools
import random
import sys
import time

sys.path.insert(0, ".")
import main as solver


def brute(n, adj):
    best = 0
    for r in range(n + 1):
        for comb in itertools.combinations(range(n), r):
            s = set(comb)
            if all(not (adj[v] >> u) & 1 for v in comb for u in comb if u > v):
                best = max(best, r)
    return n - best


def random_graph(rng, n, p):
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return adj


def regular_graph(rng, n, d):
    # Union of random perfect matchings (plus a 2-regular cycle if odd d),
    # retrying a matching that would repeat an edge.
    adj = [0] * n
    if d % 2:
        order = list(range(n))
        rng.shuffle(order)
        for i in range(n):
            u, v = order[i], order[(i + 1) % n]
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        d -= 2
    while d > 0:
        order = list(range(n))
        rng.shuffle(order)
        pairs = [(order[i], order[i + 1]) for i in range(0, n, 2)]
        if any((adj[u] >> v) & 1 for u, v in pairs):
            continue
        for u, v in pairs:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        d -= 1
    return adj


def check_random(trials=400):
    rng = random.Random(20261214)
    for t in range(trials):
        n = rng.randint(1, 16)
        p = rng.choice([0.05, 0.15, 0.3, 0.5, 0.7, 0.9])
        adj = random_graph(rng, n, p)
        got = solver.min_vertex_cover(n, adj)
        want = brute(n, adj)
        assert got == want, (n, p, got, want, adj)
    print("random-vs-brute OK", trials)


def time_batch(label, graphs):
    start = time.perf_counter()
    answers = [solver.min_vertex_cover(n, adj) for n, adj in graphs]
    elapsed = time.perf_counter() - start
    print(f"{label}: {len(graphs)} graphs in {elapsed:.3f}s answers={answers[:8]}...")
    return elapsed


def main():
    check_random(150)
    rng = random.Random(7)
    time_batch("regular d=3..13", [(40, regular_graph(rng, 40, d))
                                   for d in range(3, 14) for _ in range(4)])
    for p in (0.1, 0.2, 0.3, 0.44, 0.6, 0.8, 0.95):
        time_batch(f"G(40,{p})", [(40, random_graph(rng, 40, p))
                                  for _ in range(32)])
    # Bipartite 20+20 and trees.
    bip = []
    for _ in range(32):
        adj = [0] * 40
        for i in range(20):
            for j in range(20, 40):
                if rng.random() < 0.25:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        bip.append((40, adj))
    time_batch("bipartite", bip)
    trees = []
    for _ in range(32):
        adj = [0] * 40
        for v in range(1, 40):
            u = rng.randrange(v)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        trees.append((40, adj))
    time_batch("trees", trees)
    # Circulant and complete multipartite.
    circ = []
    for jumps in ((1, 2, 3, 4), (1, 3, 7, 11, 17), (2, 5, 9, 13, 19)):
        adj = [0] * 40
        for i in range(40):
            for j in jumps:
                adj[i] |= 1 << ((i + j) % 40)
                adj[i] |= 1 << ((i - j) % 40)
        circ.append((40, adj))
    time_batch("circulant", circ * 8)
    multi = []
    for parts in (13, 8, 5, 4, 2):
        adj = [0] * 40
        for i in range(40):
            for j in range(40):
                if i != j and i % parts != j % parts:
                    adj[i] |= 1 << j
        multi.append((40, adj))
    time_batch("multipartite", multi * 8)


def from_edges(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def structured():
    rng = random.Random(99)
    suites = {}
    # Odd-cycle unions, wheels, cliques union.
    suites["odd cycles"] = [(40, from_edges(40, [
        (base + i, base + (i + 1) % size)
        for base, size in ((0, 5), (5, 7), (12, 9), (21, 9), (30, 10))
        for i in range(size)]))]
    suites["wheel40"] = [(40, from_edges(40,
        [(0, i) for i in range(1, 40)] +
        [(i, i % 39 + 1) for i in range(1, 40)]))]
    # Kneser K(8,2): vertices are 2-subsets of 8, edges when disjoint.
    pairs = [(i, j) for i in range(8) for j in range(i + 1, 8)]
    suites["kneser82"] = [(28, from_edges(28, [
        (a, b) for a in range(28) for b in range(a + 1, 28)
        if not set(pairs[a]) & set(pairs[b])]))]
    # Paley 37: i~j when difference is a quadratic residue mod 37.
    residues = {(i * i) % 37 for i in range(1, 37)}
    suites["paley37"] = [(37, from_edges(37, [
        (i, j) for i in range(37) for j in range(i + 1, 37)
        if (j - i) % 37 in residues]))]
    # Planted cover: edges only touching a planted set of 18.
    planted = []
    for _ in range(16):
        adj = [0] * 40
        cover = set(rng.sample(range(40), 18))
        for i in range(40):
            for j in range(i + 1, 40):
                if (i in cover or j in cover) and rng.random() < 0.3:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        planted.append((40, adj))
    suites["planted18"] = planted
    # Crown: independent set matched + extra edges into a smaller set.
    crowns = []
    for _ in range(16):
        adj = [0] * 40
        for i in range(22):
            for j in range(22, 40):
                if j - 22 == i % 18 or rng.random() < 0.15:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        crowns.append((40, adj))
    suites["crown"] = crowns
    # Complements of sparse random graphs and of a 40-cycle.
    comp = []
    for _ in range(16):
        base = random_graph(rng, 40, 0.08)
        full = (1 << 40) - 1
        comp.append((40, [full & ~base[v] & ~(1 << v) for v in range(40)]))
    suites["complement sparse"] = comp
    # Hard core (regular 34) with pendant paths to reach 40.
    cores = []
    for _ in range(16):
        core = regular_graph(rng, 34, 6)
        adj = core + [0] * 6
        for k in range(6):
            u = rng.randrange(34)
            adj[u] |= 1 << (34 + k)
            adj[34 + k] |= 1 << u
        cores.append((40, adj))
    suites["core+pendants"] = cores
    # Mycielski construction iterated from K2 (triangle-free, chi grows).
    adj = from_edges(2, [(0, 1)])
    n = 2
    while n < 23:
        new = adj + [0] * (n + 1)
        for v in range(n):
            shadow = n + v
            nb = adj[v]
            new[shadow] = nb
            m = nb
            while m:
                b = m & -m
                new[b.bit_length() - 1] |= 1 << shadow
                m ^= b
            new[2 * n] |= 1 << shadow
            new[shadow] |= 1 << (2 * n)
        adj, n = new, 2 * n + 1
    suites["mycielski23"] = [(n, adj)]
    for label, graphs in suites.items():
        time_batch(label, graphs * (16 // max(1, len(graphs)) or 1))


if __name__ == "__main__":
    main()
    structured()
