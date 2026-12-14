"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Strategy (all bitmask based, vertices are bits of a Python int):
  * kernel: repeatedly take a vertex of degree <= 1 into a maximum
    independent set (always safe), which strips trees and paths whole;
  * split the remaining core into connected components;
  * a bipartite component is settled by Koenig's theorem
    (minimum vertex cover = maximum matching, Kuhn's algorithm);
  * a sparse core is searched branch-and-bound (branch on a vertex of
    most neighbours: leave it out, or take it), bounded by a greedy
    clique cover of the vertices left;
  * any other core becomes a maximum-clique search on the complement
    graph with a greedy-colouring bound, vertices ordered by
    degeneracy of the complement.
The answer per graph is N minus the maximum independent set size.
"""

import os
import sys

BIT = [1 << i for i in range(40)]


def strip_leaves(adj, mask):
    """Take every degree<=1 vertex into the independent set.

    Returns (remaining mask, number taken).  A vertex of degree 0 is
    taken alone; a vertex of degree 1 is taken and its only neighbour
    is dropped, which is safe for some maximum independent set.
    """
    deg = [0] * 40
    queue = []
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        d = (adj[v] & mask).bit_count()
        deg[v] = d
        if d <= 1:
            queue.append(v)
    taken = 0
    while queue:
        v = queue.pop()
        bit = BIT[v]
        if not mask & bit:
            continue
        if deg[v] > 1:
            continue
        taken += 1
        drop = adj[v] & mask
        mask &= ~(drop | bit)
        # neighbours of the dropped vertices lose degree
        gone = drop | bit
        while gone:
            lsb = gone & -gone
            u = lsb.bit_length() - 1
            gone ^= lsb
            nb = adj[u] & mask
            while nb:
                l2 = nb & -nb
                w = l2.bit_length() - 1
                nb ^= l2
                deg[w] -= 1
                if deg[w] == 1:
                    queue.append(w)
    return mask, taken


def components(adj, mask):
    comps = []
    rest = mask
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            neigh = 0
            f = frontier
            while f:
                lsb = f & -f
                neigh |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = neigh & rest & ~comp
            comp |= frontier
        comps.append(comp)
        rest &= ~comp
    return comps


def bipartite_matching(adj, mask):
    """Maximum matching size if the component is bipartite, else -1."""
    colour = [0, 0]
    coloured = 0
    rest = mask
    while rest:
        seed = rest & -rest
        colour[0] |= seed
        coloured |= seed
        frontier = seed
        side = 0
        while frontier:
            neigh = 0
            f = frontier
            while f:
                lsb = f & -f
                neigh |= adj[lsb.bit_length() - 1]
                f ^= lsb
            neigh &= mask
            if neigh & colour[side]:
                return -1
            nxt = neigh & ~coloured
            colour[side ^ 1] |= nxt
            coloured |= nxt
            frontier = nxt
            side ^= 1
        rest = mask & ~coloured
    left_mask, right_mask = colour
    if left_mask.bit_count() > right_mask.bit_count():
        left_mask, right_mask = right_mask, left_mask
    left = []
    m = left_mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        nbrs = []
        nb = adj[v] & right_mask
        while nb:
            l2 = nb & -nb
            nbrs.append(l2.bit_length() - 1)
            nb ^= l2
        left.append((len(nbrs), v, nbrs))
    left.sort()
    match_r = [-1] * 40
    matched = [False] * 40
    result = 0
    for _, v, nbrs in left:
        for u in nbrs:
            if match_r[u] < 0:
                match_r[u] = v
                matched[v] = True
                result += 1
                break
    nbr_of = {v: nbrs for _, v, nbrs in left}

    def augment(v, seen):
        for u in nbr_of[v]:
            if seen >> u & 1:
                continue
            seen |= BIT[u]
            w = match_r[u]
            if w < 0 or augment(w, seen):
                match_r[u] = v
                return True
        return False

    for _, v, _ in left:
        if not matched[v] and augment(v, 0):
            result += 1
    return result


def greedy_independent(adj, mask):
    """Dynamic greedy: always take a vertex of fewest neighbours left.
    A strong incumbent makes the exact searches prune far earlier."""
    avail = mask
    cnt = 0
    while avail:
        m = avail
        best_v = -1
        best_d = 99
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & avail).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
        cnt += 1
        avail &= ~(adj[best_v] | BIT[best_v])
    return cnt


def clique_cover_bound(adj, mask):
    """Greedy partition into cliques; an independent set meets each
    clique at most once, so the number of cliques bounds its size."""
    cnt = 0
    rest = mask
    while rest:
        cnt += 1
        lsb = rest & -rest
        v = lsb.bit_length() - 1
        rest &= ~lsb
        cand = rest & adj[v]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            rest &= ~lsb
            cand &= adj[v]
    return cnt


def mis_sparse(adj, mask):
    """Branch and bound maximum independent set for a sparse core."""
    best = greedy_independent(adj, mask)
    bit = BIT

    def rec(mask, cur):
        nonlocal best
        while True:
            if not mask:
                if cur > best:
                    best = cur
                return
            if cur + mask.bit_count() <= best:
                return
            m = mask
            maxv = -1
            maxd = -1
            leaf = -1
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > maxd:
                    maxd = d
                    maxv = v
            if leaf >= 0:
                cur += 1
                mask &= ~(adj[leaf] | bit[leaf])
                continue
            break
        if cur + clique_cover_bound(adj, mask) <= best:
            return
        rec(mask & ~bit[maxv], cur)
        rec(mask & ~(adj[maxv] | bit[maxv]), cur + 1)

    rec(mask, 0)
    return best


def degeneracy_order(adj, mask):
    """Vertices ordered so the densest core of the complement comes
    first: repeatedly remove a vertex of most neighbours here (fewest
    in the complement), then reverse the removal order."""
    deg = [0] * 40
    buckets = [0] * 40
    top = 0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        d = (adj[v] & mask).bit_count()
        deg[v] = d
        buckets[d] |= lsb
        if d > top:
            top = d
    rest = mask
    removal = []
    while rest:
        while not buckets[top]:
            top -= 1
        lsb = buckets[top] & -buckets[top]
        v = lsb.bit_length() - 1
        buckets[top] &= ~lsb
        rest &= ~lsb
        removal.append(v)
        nb = adj[v] & rest
        while nb:
            l2 = nb & -nb
            w = l2.bit_length() - 1
            nb ^= l2
            buckets[deg[w]] &= ~l2
            deg[w] -= 1
            buckets[deg[w]] |= l2
    removal.reverse()
    return removal


def mis_dense(adj, mask, avg_deg=0):
    """Maximum independent set as a maximum clique of the complement,
    branch and bound with a greedy colouring bound."""
    if avg_deg > 14:
        # degeneracy ordering costs O(edges); a plain degree order is
        # just as good when the complement is this sparse
        verts = []
        m = mask
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        verts.sort(key=lambda v: (adj[v] & mask).bit_count())
    else:
        verts = degeneracy_order(adj, mask)
    n = len(verts)
    pos = [0] * 40
    for i, v in enumerate(verts):
        pos[v] = i
    full = (1 << n) - 1
    cadj = [0] * n
    notclosed = [0] * n
    for i, v in enumerate(verts):
        nbrs = adj[v] & mask
        if nbrs.bit_count() * 2 <= n:
            translated = 0
            mm = nbrs
            while mm:
                lsb = mm & -mm
                translated |= BIT[pos[lsb.bit_length() - 1]]
                mm ^= lsb
            cm = full & ~translated & ~BIT[i]
        else:
            cm = 0
            mm = mask & ~adj[v] & ~BIT[v]
            while mm:
                lsb = mm & -mm
                cm |= BIT[pos[lsb.bit_length() - 1]]
                mm ^= lsb
        cadj[i] = cm
        notclosed[i] = full & ~cm & ~BIT[i]
    best = greedy_independent(adj, mask)
    bit = BIT

    def expand(cand, depth):
        nonlocal best
        if depth + cand.bit_count() <= best:
            return
        order = []
        bounds = []
        order_append = order.append
        bounds_append = bounds.append
        uncoloured = cand
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order_append(v)
                bounds_append(colour)
                uncoloured &= ~lsb
                avail &= notclosed[v]
        for v, bound in zip(reversed(order), reversed(bounds)):
            if depth + bound <= best:
                return
            new = cand & cadj[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~bit[v]

    expand(full, 0)
    return best


def cover_size(adj, n):
    mask = (1 << n) - 1
    core, taken = strip_leaves(adj, mask)
    independent = taken
    if core:
        for comp in components(adj, core):
            size = comp.bit_count()
            edges2 = 0
            m = comp
            while m:
                lsb = m & -m
                edges2 += (adj[lsb.bit_length() - 1] & comp).bit_count()
                m ^= lsb
            avg_deg = edges2 / size
            matching = -1
            if avg_deg <= 12:
                matching = bipartite_matching(adj, comp)
            if matching >= 0:
                independent += size - matching
            elif avg_deg <= 3.8 or (size <= 28 and avg_deg <= 6):
                independent += mis_sparse(adj, comp)
            else:
                independent += mis_dense(adj, comp, avg_deg)
    return n - independent


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        bit = BIT
        end = idx + 2 * m
        for k in range(idx, end, 2):
            u = nums[k]
            v = nums[k + 1]
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        idx = end
        out.append(str(cover_size(adj, n)))
    return "\n".join(out) + "\n"


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    try:
        names = [name for name in os.listdir(input_dir)
                 if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(input_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs(output_dir, exist_ok=True)
        with open(os.path.join(output_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
