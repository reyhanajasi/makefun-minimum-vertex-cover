"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Reads the single batch file in /input and writes one answer per graph to
/output.  Minimum vertex cover = N - maximum independent set (MIS), so
each connected component is solved as an MIS problem over integer
bitmask adjacency (duplicate edges collapse through the bitmask OR).

Dispatch per component, chosen by measured behaviour on the public
examples and synthetic graphs of the hidden-test kinds:
  * dense-enough leafless cores: Tomita-style maximum-clique branch and
    bound on the complement graph, bounded by a greedy colouring
    (colour classes are bitmasks);
  * sparse or small cores: MIS branch and bound with degree<=1
    reduction, branching on a maximum-degree vertex, and a greedy
    incumbent for pruning.
Leaves/isolated vertices are stripped first (a leaf is always in some
maximum independent set), and components are solved separately.
"""

import os
import sys

BIT = tuple(1 << i for i in range(40))


def mis_plain(adj, mask):
    """MIS size of the induced subgraph on mask: leaf reduction +
    branch on a maximum-degree vertex (include it, or exclude it)."""
    # Greedy incumbent: repeatedly take a minimum-degree vertex.
    rem = mask
    best = 0
    while rem:
        bv = -1
        bd = 99
        m = rem
        while m:
            l = m & -m
            v = l.bit_length() - 1
            m ^= l
            d = (adj[v] & rem).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        rem &= ~(adj[bv] | BIT[bv])

    def rec(rem, cur):
        nonlocal best
        while True:
            if not rem:
                if cur > best:
                    best = cur
                return
            if cur + rem.bit_count() <= best:
                return
            bv = -1
            bd = -1
            leaf = -1
            lnb = 0
            m = rem
            while m:
                l = m & -m
                v = l.bit_length() - 1
                m ^= l
                nb = adj[v] & rem
                d = nb.bit_count()
                if d <= 1:
                    leaf = v
                    lnb = nb
                    break
                if d > bd:
                    bd = d
                    bv = v
            if leaf < 0:
                break
            # Isolated vertex, or leaf: taking it is always safe.
            cur += 1
            rem &= ~(lnb | BIT[leaf])
        rec(rem & ~(adj[bv] | BIT[bv]), cur + 1)
        rec(rem & ~BIT[bv], cur)

    rec(mask, 0)
    return best


def mis_tomita(adj, comp):
    """MIS size of the induced subgraph on comp, as a maximum clique in
    the complement graph with a greedy-colouring bound."""
    cadj = [0] * len(adj)
    m = comp
    while m:
        l = m & -m
        v = l.bit_length() - 1
        m ^= l
        cadj[v] = comp & ~adj[v] & ~l
    # Greedy incumbent: maximum-degree greedy clique in the complement.
    rem = comp
    best = 0
    while rem:
        bv = -1
        bd = -1
        m = rem
        while m:
            l = m & -m
            v = l.bit_length() - 1
            m ^= l
            d = (cadj[v] & rem).bit_count()
            if d > bd:
                bd = d
                bv = v
        best += 1
        rem &= cadj[bv]

    cadj = tuple(cadj)

    def expand(cur, p, cadj=cadj):
        nonlocal best
        if cur + p.bit_count() <= best:
            return
        # Greedy colouring of the complement; classes[c] is a bitmask
        # of vertices coloured c+1, so cur+c+1 bounds any clique that
        # continues from those vertices.
        classes = []
        app = classes.append
        rem = p
        while rem:
            avail = rem
            cls = 0
            while avail:
                l = avail & -avail
                v = l.bit_length() - 1
                cls |= l
                rem ^= l
                avail &= ~(l | cadj[v])
            app(cls)
        for ci in range(len(classes) - 1, -1, -1):
            if cur + ci + 1 <= best:
                return
            cls = classes[ci]
            while cls:
                l = cls & -cls
                v = l.bit_length() - 1
                cls ^= l
                new_p = p & cadj[v]
                if new_p:
                    expand(cur + 1, new_p)
                elif cur + 1 > best:
                    best = cur + 1
                p ^= l

    expand(0, comp)
    return best


def components(adj, mask):
    """Connected components of the induced subgraph on mask, as masks."""
    comps = []
    while mask:
        seed = mask & -mask
        comp = seed
        front = seed
        mask ^= seed
        while front:
            nb = 0
            m = front
            while m:
                l = m & -m
                v = l.bit_length() - 1
                m ^= l
                nb |= adj[v]
            front = nb & mask
            comp |= front
            mask &= ~front
        comps.append(comp)
    return comps


def strip_leaves(adj, mask):
    """Remove degree<=1 vertices into the independent set.

    Returns (taken, core_mask).  A leaf can always be taken (its only
    neighbour is then excluded); an isolated vertex is always taken.
    """
    deg = [0] * len(adj)
    queue = []
    m = mask
    while m:
        l = m & -m
        v = l.bit_length() - 1
        m ^= l
        d = (adj[v] & mask).bit_count()
        deg[v] = d
        if d <= 1:
            queue.append(v)
    taken = 0
    core = mask
    qi = 0
    while qi < len(queue):
        v = queue[qi]
        qi += 1
        if not (core >> v) & 1:
            continue
        nb = adj[v] & core
        if nb & (nb - 1):
            continue
        taken += 1
        remove = nb | BIT[v]
        core &= ~remove
        m = remove
        while m:
            l = m & -m
            u = l.bit_length() - 1
            m ^= l
            nn = adj[u] & core
            while nn:
                l2 = nn & -nn
                w = l2.bit_length() - 1
                nn ^= l2
                deg[w] -= 1
                if deg[w] <= 1:
                    queue.append(w)
    return taken, core


def solve_one(n, adj):
    """Exact minimum vertex cover size of one graph."""
    deg = [a.bit_count() for a in adj]
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    if not active:
        return 0
    cover = 0
    for comp in components(adj, active):
        cn = comp.bit_count()
        s = 0
        mn = 99
        m = comp
        while m:
            l = m & -m
            v = l.bit_length() - 1
            m ^= l
            d = deg[v]
            s += d
            if d < mn:
                mn = d
        if cn > 24 and mn >= 2 and s >= 3 * cn:
            mis = mis_tomita(adj, comp)
        else:
            taken, core = strip_leaves(adj, comp)
            mis = taken
            if core:
                for sub in components(adj, core):
                    sn = sub.bit_count()
                    if sn > 24:
                        ss = 0
                        m = sub
                        while m:
                            l = m & -m
                            v = l.bit_length() - 1
                            m ^= l
                            ss += (adj[v] & sub).bit_count()
                        if ss >= 9 * sn // 2:
                            mis += mis_tomita(adj, sub)
                            continue
                    mis += mis_plain(adj, sub)
        cover += cn - mis
    return cover


def solve_bytes(data):
    """Parse one batch (bytes) and return the answer lines as bytes."""
    it = iter(map(int, data.split()))
    t = next(it)
    out = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        out.append(str(solve_one(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    # Optional path arguments are for local testing only; grading runs
    # with no arguments and uses /input -> /output.
    if len(sys.argv) > 1:
        in_path = sys.argv[1]
        out_path = sys.argv[2] if len(sys.argv) > 2 else in_path + ".out"
    else:
        name = [x for x in os.listdir("/input") if x.endswith(".in")][0]
        in_path = "/input/" + name
        out_path = "/output/" + name[:-3] + ".out"
        os.makedirs("/output", exist_ok=True)
    with open(in_path, "rb") as f:
        data = f.read()
    result = solve_bytes(data)
    with open(out_path, "wb") as f:
        f.write(result)
    # Output is written and closed; skip interpreter shutdown work.
    os._exit(0)


if __name__ == "__main__":
    main()
