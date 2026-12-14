import os
import sys


def solve_graph(n, adj, forced):
    # adj: list of neighbor bitmasks over vertices 0..n-1 (self-loops already
    # removed and counted in `forced`). Returns the minimum vertex cover size.
    total = forced
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    while active:
        comp, color0, color1, bipartite = flood(active & -active, active, adj)
        active &= ~comp
        if bipartite:
            total += bipartite_cover(color0, color1, adj)
        else:
            total += general_cover(comp, adj)
    return total


def flood(seed_bit, allowed, adj):
    # Bit-parallel BFS from seed_bit inside `allowed`, 2-coloring on the way.
    # Returns (component mask, color0 mask, color1 mask, is_bipartite).
    color0 = seed_bit
    color1 = 0
    frontier = seed_bit
    front_is0 = True
    bipartite = True
    while frontier:
        nb = 0
        f = frontier
        while f:
            lsb = f & -f
            f ^= lsb
            nb |= adj[lsb.bit_length() - 1]
        if front_is0:
            if nb & color0:
                bipartite = False
            frontier = nb & allowed & ~color0 & ~color1
            color1 |= frontier
        else:
            if nb & color1:
                bipartite = False
            frontier = nb & allowed & ~color0 & ~color1
            color0 |= frontier
        front_is0 = not front_is0
    return color0 | color1, color0, color1, bipartite


def bipartite_cover(color0, color1, adj):
    # Koenig: minimum vertex cover size = maximum matching size. The smaller
    # color class goes on the left of the matching.
    if color0.bit_count() > color1.bit_count():
        color0, color1 = color1, color0
    ridx = {}
    scan = color1
    while scan:
        lsb = scan & -scan
        scan ^= lsb
        ridx[lsb.bit_length() - 1] = len(ridx)
    ladj = []
    scan = color0
    while scan:
        lsb = scan & -scan
        scan ^= lsb
        lst = []
        nb = adj[lsb.bit_length() - 1] & color1
        while nb:
            lsb2 = nb & -nb
            lst.append(ridx[lsb2.bit_length() - 1])
            nb ^= lsb2
        ladj.append(lst)
    return max_matching(ladj, len(ridx))


def max_matching(ladj, n_right):
    # Greedy pre-matching, then Kuhn augmenting paths for the rest.
    match_r = [-1] * n_right
    matched_l = [False] * len(ladj)
    matching = 0
    for u, lst in enumerate(ladj):
        for w in lst:
            if match_r[w] < 0:
                match_r[w] = u
                matched_l[u] = True
                matching += 1
                break

    def augment(u, seen):
        for w in ladj[u]:
            if seen[w]:
                continue
            seen[w] = True
            if match_r[w] < 0 or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    for u in range(len(ladj)):
        if not matched_l[u] and augment(u, [False] * n_right):
            matching += 1
    return matching


def general_cover(comp, adj):
    # Kernelize the component (in the original vertex indices) with safe
    # reductions for maximum independent set, then solve each remaining
    # component exactly: bipartite ones by Koenig, the rest by a
    # maximum-clique search on the complement graph. Cover = m - alpha.
    m = comp.bit_count()
    alive = comp
    alpha = 0
    while True:
        reduced = False
        scan = alive
        while scan:
            lsb = scan & -scan
            scan ^= lsb
            if not (alive & lsb):
                continue
            v = lsb.bit_length() - 1
            nb = adj[v] & alive
            if not nb:
                # Isolated vertex: joins the independent set.
                alive &= ~lsb
                alpha += 1
                reduced = True
            elif not (nb & (nb - 1)):
                # Leaf: it joins some maximum independent set; drop it and
                # its only neighbor.
                alive &= ~(lsb | nb)
                alpha += 1
                reduced = True
            elif nb.bit_count() == 2:
                # Degree-2 vertex whose neighbors are adjacent: it lies in
                # some maximum independent set (swap it for either neighbor),
                # so take it and drop the whole triangle.
                a = (nb & -nb).bit_length() - 1
                b = (nb ^ (1 << a)).bit_length() - 1
                if adj[a] & (1 << b):
                    alive &= ~(lsb | nb)
                    alpha += 1
                    reduced = True
        if not reduced:
            break

    rest = alive
    while rest:
        sub, color0, color1, bipartite = flood(rest & -rest, alive, adj)
        rest &= ~sub
        if bipartite:
            alpha += sub.bit_count() - bipartite_cover(color0, color1, adj)
        else:
            alpha += max_independent_set(sub, adj)
    return m - alpha


def max_independent_set(sub, adj):
    # Maximum clique of the complement graph restricted to `sub`, by a
    # bitmask branch and bound with a greedy-coloring bound (MCS style):
    # color classes of the complement are cliques of the original graph, so
    # the color number of a vertex bounds what its branch can still add.
    verts = []
    scan = sub
    while scan:
        lsb = scan & -scan
        scan ^= lsb
        verts.append(lsb.bit_length() - 1)
    k = len(verts)
    # Order by ascending degree here = descending complement degree, so the
    # greedy coloring meets high-degree complement vertices first.
    verts.sort(key=lambda v: (adj[v] & sub).bit_count())
    remap = [-1] * len(adj)
    for i, v in enumerate(verts):
        remap[v] = i
    full = (1 << k) - 1
    gadj = [0] * k
    cadj = [0] * k
    for i, v in enumerate(verts):
        mask = 0
        nb = adj[v] & sub
        while nb:
            lsb = nb & -nb
            nb ^= lsb
            mask |= 1 << remap[lsb.bit_length() - 1]
        gadj[i] = mask
        cadj[i] = full ^ mask ^ (1 << i)

    # Greedy independent set (index order is lowest degree first).
    taken = 0
    best = 0
    for v in range(k):
        if not (gadj[v] & taken):
            taken |= 1 << v
            best += 1

    sys.setrecursionlimit(10000)

    # In a sparse complement graph the coloring bound alone is loose, but a
    # vertex that could still beat the incumbent needs many neighbors inside
    # the candidate set; pruning low-degree candidates (a k-core pass) then
    # collapses the search. Enable it only when the complement is sparse.
    total_cdeg = 0
    for v in range(k):
        total_cdeg += cadj[v].bit_count()
    prune_low_degree = total_cdeg * 2 < k * (k - 1)

    if not prune_low_degree:
        # Harder instances (dense complement): a dynamic greedy independent
        # set, always taking a minimum-degree vertex of what remains, gives
        # a stronger starting bound and cuts the search tree.
        cand = full
        dyn = 0
        while cand:
            bv = -1
            bd = k + 1
            scan = cand
            while scan:
                lsb = scan & -scan
                scan ^= lsb
                d = (gadj[lsb.bit_length() - 1] & cand).bit_count()
                if d < bd:
                    bd = d
                    bv = lsb.bit_length() - 1
            dyn += 1
            cand &= ~gadj[bv] & ~(1 << bv)
        if dyn > best:
            best = dyn

    def expand(cand, depth):
        nonlocal best
        if depth + cand.bit_count() <= best:
            return
        if prune_low_degree:
            need = best - depth
            if need > 0:
                while True:
                    drop = 0
                    scan = cand
                    while scan:
                        lsb = scan & -scan
                        scan ^= lsb
                        if (cadj[lsb.bit_length() - 1] & cand).bit_count() < need:
                            drop |= lsb
                    if not drop:
                        break
                    cand &= ~drop
                    if not cand:
                        return
        # Greedy coloring of cand in the complement graph.
        order = []
        bounds = []
        rem = cand
        color = 0
        while rem:
            color += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(color)
                rem &= ~lsb
                avail &= ~cadj[v] & rem
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = order[i]
            new = cand & cadj[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)

    expand(full, 0)
    return best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    if not names:
        names = list(os.listdir(in_dir))
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        ints = list(map(int, data.split()))
        answers = []
        if ints:
            pos = 1
            t = ints[0]
            for _ in range(t):
                n = ints[pos]
                m = ints[pos + 1]
                pos += 2
                adj = [0] * n
                loops = 0
                for _ in range(m):
                    u = ints[pos]
                    v = ints[pos + 1]
                    pos += 2
                    if u == v:
                        loops |= 1 << u
                    else:
                        adj[u] |= 1 << v
                        adj[v] |= 1 << u
                forced = 0
                if loops:
                    forced = loops.bit_count()
                    scan = loops
                    while scan:
                        lsb = scan & -scan
                        scan ^= lsb
                        adj[lsb.bit_length() - 1] = 0
                    for v in range(n):
                        adj[v] &= ~loops
                answers.append(solve_graph(n, adj, forced))
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "wb") as fh:
            fh.write(("\n".join(map(str, answers)) + "\n").encode())


main()
