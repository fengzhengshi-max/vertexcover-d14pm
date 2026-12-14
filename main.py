"""Exact minimum vertex cover for batches of small undirected graphs.

Reads the single batch file in /input/<id>.in and writes one integer per
graph (the size of a minimum vertex cover) to /output/<id>.out.  When
/input is absent (local sample check) it reads stdin and writes stdout.

Method, per graph:
  * isolated vertices never belong to a cover and are dropped;
  * the graph is split into connected components (bitmask BFS), whose
    covers add up -- this turns disjoint unions into tiny subproblems;
  * the same BFS layers test bipartiteness for free (an edge inside one
    colour class means an odd cycle); bipartite components are solved
    in polynomial time by Koenig's theorem: minimum vertex cover size
    equals maximum matching size (Kuhn's augmenting-path algorithm);
  * every other component is solved exactly as a maximum independent
    set, i.e. a maximum clique in the complement graph, with Tomita's
    MCQ branch and bound: greedy colouring of the complement gives an
    upper bound per branch, vertices are relabelled by increasing
    degree first (so colour classes are seeded with the vertices that
    are hardest to place), and a min-degree greedy independent set
    seeds the incumbent.

All graph data lives in Python int bitmasks (at most 40 vertices), so
neighbourhood operations are single machine-word-style big-int ops.
Standard library only, no network.
"""

import os
import sys


def _matching_size(adj, left):
    """Maximum bipartite matching size; adj is a list of bitmasks,
    left is the list of vertices on one side."""
    match_r = {}

    def augment(u, seen):
        nb = adj[u]
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    size = 0
    for u in left:
        if augment(u, set()):
            size += 1
    return size


def _mcq_mis_size(n, adj):
    """Maximum independent set size of a connected non-bipartite graph
    given by adjacency bitmasks adj[0..n-1], via maximum clique search
    (MCQ) on the complement graph."""
    # Relabel by increasing degree: in the complement these vertices
    # have the largest degree, which makes greedy colour classes fill
    # up faster and tightens the colouring bound.
    order = sorted(range(n), key=lambda v: adj[v].bit_count())
    idx = [0] * n
    for i, v in enumerate(order):
        idx[v] = i
    radj = [0] * n
    for v in range(n):
        nb = adj[v]
        mm = 0
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            mm |= 1 << idx[u]
        radj[idx[v]] = mm
    adj = radj

    full = (1 << n) - 1
    cadj = [full & ~adj[i] & ~(1 << i) for i in range(n)]

    # Incumbent: min-degree greedy independent set.
    alive = full
    best = 0
    while alive:
        m = alive
        bv = -1
        bd = n + 1
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & alive).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d == 0:
                    break
        best += 1
        alive &= ~(adj[bv] | (1 << bv))

    def expand(P, depth):
        nonlocal best
        cadj_local = cadj
        # Greedy colouring of the complement induced on P: colour
        # classes are cliques of the original graph, so a branch can
        # add at most (its colour number) further vertices.
        verts = []
        cols = []
        va = verts.append
        ca = cols.append
        color = 0
        p = P
        while p:
            color += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                va(v)
                ca(color)
                p &= ~lsb
                avail &= ~lsb
                avail &= ~cadj_local[v]
        bb = best
        for i in range(len(verts) - 1, -1, -1):
            if depth + cols[i] <= bb:
                return
            v = verts[i]
            new_p = P & cadj_local[v]
            if new_p:
                expand(new_p, depth + 1)
                bb = best
            elif depth + 1 > bb:
                bb = depth + 1
                best = bb
            P &= ~(1 << v)

    expand(full, 0)
    return best


def solve_graph(n, adj):
    """Exact minimum vertex cover size of the graph (n, adj bitmasks)."""
    # Drop isolated vertices; they are in no edge and no cover.
    rest = 0
    for v in range(n):
        if adj[v]:
            rest |= 1 << v
    total = 0
    while rest:
        # Bitmask BFS for one component, tracking bipartiteness:
        # layers alternate colours, so an edge from a layer back into
        # its own colour class proves an odd cycle.
        seed = rest & -rest
        comp = seed
        colour = [seed, 0]      # vertices of each BFS colour
        frontier = seed
        parity = 0
        bipartite = True
        while frontier:
            nxt = 0
            m = frontier
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nxt |= adj[v]
            if nxt & colour[parity]:
                bipartite = False
            frontier = nxt & rest & ~comp
            parity ^= 1
            colour[parity] |= frontier
            comp |= frontier
        rest &= ~comp

        verts = []
        m = comp
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        k = len(verts)
        if k == 1:
            continue  # unreachable (isolated dropped), kept for safety
        if bipartite:
            left = []
            m = colour[0]
            while m:
                lsb = m & -m
                left.append(lsb.bit_length() - 1)
                m ^= lsb
            total += _matching_size(adj, left)
        elif comp == (1 << n) - 1:
            # Single component spanning every vertex (the common hard
            # case): hand the adjacency straight to the search instead
            # of remapping it onto 0..k-1 first.
            total += n - _mcq_mis_size(n, adj)
        else:
            idx = {v: i for i, v in enumerate(verts)}
            sub = [0] * k
            for v in verts:
                nb = adj[v] & comp
                mm = 0
                while nb:
                    lsb = nb & -nb
                    u = lsb.bit_length() - 1
                    nb ^= lsb
                    mm |= 1 << idx[u]
                sub[idx[v]] = mm
            total += k - _mcq_mis_size(k, sub)
    return total


def solve_batch(data):
    """Parse the whole batch (bytes) and return the answer lines."""
    nums = list(map(int, data.split()))
    if not nums:
        return []
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    return out


def main():
    name = None
    data = None
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
        if names:
            name = names[0]
            with open("/input/" + name, "rb") as fh:
                data = fh.read()
    except OSError:
        name = None
        data = None
    if data is None:
        data = sys.stdin.buffer.read()
    text = "\n".join(solve_batch(data))
    if text:
        text += "\n"
    if name is not None:
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
