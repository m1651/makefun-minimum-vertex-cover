"""Exact minimum vertex cover sizes for batches of small graphs.

The cover size of a graph is N minus the size of a maximum independent
set.  Adjacency is kept as integer bitmasks, so duplicate edges collapse
on their own.  The independent-set search is a branch and bound in the
style of Tomita's maximum-clique search on the complement graph: the
remaining vertices are partitioned greedily into cliques of the original
graph (a colouring of the complement), which bounds how many more
independent vertices any branch can still add, and branching takes a
vertex from the last clique first, then drops it.

Around that core sit reductions that matter on the structured cases.
Connected components are solved separately, since a bound gap in each
of several components would otherwise multiply through the search, and
sparse bipartite graphs are settled directly by a maximum matching
(Koenig's theorem).  A vertex whose neighbours form a clique (in
particular a vertex of degree at most one) can always be placed in some
maximum independent set, so such vertices are peeled off before the
search when they exist.  For very sparse graphs the search itself also
tracks candidate vertices that may have dropped to degree at most one
after a branch removes their neighbours, and takes them immediately.
Medium-density graphs whose degrees vary widely are relabelled in
increasing degree order, which makes the clique partition and the
branching order follow degree for free through the bit positions.

Input: the sole file in MAKEFUN_INPUT_DIR (fallback /input), holding T
graphs.  Output: the matching .out file in MAKEFUN_OUTPUT_DIR (fallback
/output), one cover size per line.
"""

import os

BITS = [1 << i for i in range(64)]
# Vertex labels, N and T are all at most 64, so their decimal tokens map
# through this table; only an edge count M above 64 needs int().
TOKENS = {str(i).encode(): i for i in range(65)}


def _components(adj, mask):
    """Components of the induced subgraph on mask, with bipartitions.

    Returns (components, parts): component masks, and a list of
    (colour0, colour1) masks per component, or None for parts when some
    component is not bipartite.
    """
    comps = []
    parts = []
    bip = True
    rest = mask
    while rest:
        lsb = rest & -rest
        seen = lsb
        frontier = lsb
        c0 = lsb
        c1 = 0
        level = 0
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            if bip and nxt & (c0 if level % 2 == 0 else c1):
                bip = False
            frontier = nxt & rest & ~seen
            seen |= frontier
            level += 1
            if bip:
                if level % 2:
                    c1 |= frontier
                else:
                    c0 |= frontier
        comps.append(seen)
        parts.append((c0, c1))
        rest ^= seen
    return comps, parts if bip else None


def _extract(adj, mask, verts):
    """Adjacency list of the induced subgraph, relabelled by verts order."""
    pos = [0] * len(adj)
    for i, v in enumerate(verts):
        pos[v] = i
    sub = []
    for v in verts:
        mm = adj[v] & mask
        nm = 0
        while mm:
            b = mm & -mm
            nm |= BITS[pos[b.bit_length() - 1]]
            mm ^= b
        sub.append(nm)
    return sub


def _alpha_bipartite(adj, parts, degs):
    """Maximum independent set size of a bipartite graph, by matching."""
    n = len(adj)
    total = 0
    for c0, c1 in parts:
        if c0.bit_count() > c1.bit_count():
            c0, c1 = c1, c0
        left = []
        mm = c0
        while mm:
            b = mm & -mm
            left.append(b.bit_length() - 1)
            mm ^= b
        left.sort(key=degs.__getitem__)
        match_r = [-1] * n
        seen = [0] * n
        mark = 0
        matching = 0
        unmatched = []
        for u in left:
            mm = adj[u]
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                if match_r[v] < 0:
                    match_r[v] = u
                    matching += 1
                    break
            else:
                unmatched.append(u)

        def augment(u):
            mm = adj[u]
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                if seen[v] == mark:
                    continue
                seen[v] = mark
                if match_r[v] < 0 or augment(match_r[v]):
                    match_r[v] = u
                    return True
            return False

        for u in unmatched:
            mark += 1
            if augment(u):
                matching += 1
        total += (c0 | c1).bit_count() - matching
    return total


def _bbmc(adj, mask, order):
    """Maximum independent set size within mask, by clique-cover bound."""
    # keep[v] clears v and its neighbours: what remains after taking v.
    keep = [~(a | BITS[i]) for i, a in enumerate(adj)]
    best = 0
    rest = mask
    for v in order:
        if rest & BITS[v]:
            best += 1
            rest &= keep[v]

    def expand(mask, cur):
        nonlocal best
        if not mask:
            if cur > best:
                best = cur
            return
        classes = []
        append = classes.append
        rest = mask
        while rest:
            lsb = rest & -rest
            cls = lsb
            rest ^= lsb
            cand = rest & adj[lsb.bit_length() - 1]
            while cand:
                lsb = cand & -cand
                cls |= lsb
                rest ^= lsb
                cand &= adj[lsb.bit_length() - 1]
            append(cls)
        nc = len(classes)
        cls = classes[-1]
        while True:
            if cur + nc <= best:
                return
            lsb = cls & -cls
            expand(mask & keep[lsb.bit_length() - 1], cur + 1)
            mask ^= lsb
            cls ^= lsb
            if not mask:
                if cur > best:
                    best = cur
                return
            if not cls:
                nc -= 1
                if not nc:
                    return
                cls = classes[nc - 1]

    expand(mask, 0)
    return best


def _leafcand(adj, mask, order, degs):
    """Branch and bound for sparse graphs, taking leaves as they appear."""
    closed = [a | BITS[i] for i, a in enumerate(adj)]
    keep = [~c for c in closed]
    best = 0
    rest = mask
    for v in order:
        if rest & BITS[v]:
            best += 1
            rest &= keep[v]
    cand0 = 0
    for v in order:
        if degs[v] > 1:
            break
        if mask & BITS[v]:
            cand0 |= BITS[v]

    def expand(mask, cur, cand):
        nonlocal best
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            if not mask & lsb:
                continue
            if (adj[v] & mask).bit_count() <= 1:
                cur += 1
                removed = closed[v] & mask
                mask &= keep[v]
                while removed:
                    b = removed & -removed
                    cand |= adj[b.bit_length() - 1]
                    removed ^= b
                cand &= mask
        if not mask:
            if cur > best:
                best = cur
            return
        classes = []
        append = classes.append
        rest = mask
        while rest:
            lsb = rest & -rest
            cls = lsb
            rest ^= lsb
            cand2 = rest & adj[lsb.bit_length() - 1]
            while cand2:
                lsb = cand2 & -cand2
                cls |= lsb
                rest ^= lsb
                cand2 &= adj[lsb.bit_length() - 1]
            append(cls)
        nc = len(classes)
        cls = classes[-1]
        while True:
            if cur + nc <= best:
                return
            lsb = cls & -cls
            v = lsb.bit_length() - 1
            child = mask & keep[v]
            # Only neighbours of removed vertices can become leaves.
            cc = 0
            removed = closed[v] & mask
            while removed:
                b = removed & -removed
                cc |= adj[b.bit_length() - 1]
                removed ^= b
            expand(child, cur + 1, cc & child)
            mask ^= lsb
            cls ^= lsb
            if not mask:
                if cur > best:
                    best = cur
                return
            if not cls:
                nc -= 1
                if not nc:
                    return
                cls = classes[nc - 1]

    expand(mask, 0, cand0)
    return best


def _alpha_mask(adj, mask, degs, order):
    """Maximum independent set size within a connected mask.

    degs holds the degree of each vertex of mask within mask, and order
    lists labels by increasing degs (labels outside mask may appear).
    """
    k = mask.bit_count()
    total_deg = 0
    min_deg = 99
    max_deg = 0
    mm = mask
    while mm:
        b = mm & -mm
        d = degs[b.bit_length() - 1]
        mm ^= b
        total_deg += d
        if d < min_deg:
            min_deg = d
        if d > max_deg:
            max_deg = d
    avg_deg = total_deg / k

    if avg_deg <= 4.5 and (min_deg <= 2 or avg_deg <= 3.2):
        return _leafcand(adj, mask, order, degs)

    # Peel simplicial vertices of degree at most three.
    taken = 0
    peeled = False
    if min_deg <= 2:
        closed = [a | BITS[i] for i, a in enumerate(adj)]
        cand = 0
        for v in order:
            if degs[v] > 3:
                break
            if mask & BITS[v]:
                cand |= BITS[v]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            if not mask & lsb:
                continue
            nb = adj[v] & mask
            if nb.bit_count() <= 3:
                ok = True
                mm = nb
                while mm:
                    b = mm & -mm
                    u = b.bit_length() - 1
                    mm ^= b
                    if nb & ~adj[u] & ~b:
                        ok = False
                        break
                if ok:
                    taken += 1
                    peeled = True
                    removed = closed[v] & mask
                    mask &= ~closed[v]
                    while removed:
                        b = removed & -removed
                        cand |= adj[b.bit_length() - 1]
                        removed ^= b
                    cand &= mask
        if not mask:
            return taken
        if peeled:
            comps, _ = _components(adj, mask)
            if len(comps) > 1:
                total = taken
                for comp in comps:
                    k = comp.bit_count()
                    if k == 1:
                        total += 1
                        continue
                    if k <= 22:
                        verts = []
                        mm = comp
                        while mm:
                            b = mm & -mm
                            verts.append(b.bit_length() - 1)
                            mm ^= b
                        total += alpha(_extract(adj, comp, verts), k, True)
                        continue
                    degs2 = list(degs)
                    verts = []
                    mm = comp
                    while mm:
                        b = mm & -mm
                        v = b.bit_length() - 1
                        mm ^= b
                        verts.append(v)
                        degs2[v] = (adj[v] & comp).bit_count()
                    order2 = sorted(verts, key=degs2.__getitem__)
                    total += _alpha_mask(adj, comp, degs2, order2)
                return total

    # Relabel medium-density, degree-varying graphs by increasing degree.
    # It pays only when the independent set is well under half the graph;
    # with a large independent set the search is already short.
    k = mask.bit_count()
    if k >= 28:
        if peeled:
            vals = []
            verts = []
            mm = mask
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                vals.append((adj[v] & mask).bit_count())
                verts.append(v)
            avg_in = sum(vals) / k
            spread = max(vals) - min(vals)
        else:
            avg_in = avg_deg
            spread = max_deg - min_deg
            verts = None
        if 4.5 < avg_in <= 9.5 and spread >= 6:
            greedy = 0
            rest = mask
            for v in order:
                if rest & BITS[v]:
                    greedy += 1
                    rest &= ~(adj[v] | BITS[v])
            if greedy * 20 <= 9 * k:
                if peeled:
                    verts = [v for _, v in sorted(zip(vals, verts))]
                else:
                    verts = [v for v in order if mask & BITS[v]]
                return taken + _bbmc(_extract(adj, mask, verts),
                                      (1 << k) - 1, range(k))
    return taken + _bbmc(adj, mask, order)


def alpha(adj, n, connected=False):
    """Size of a maximum independent set of the graph given by adj."""
    if n <= 1:
        return n
    full = (1 << n) - 1
    degs = [a.bit_count() for a in adj]
    order = sorted(range(n), key=degs.__getitem__)
    if connected:
        return _alpha_mask(adj, full, degs, order)
    comps, parts = _components(adj, full)
    if parts is not None and sum(degs) <= 12 * n:
        return _alpha_bipartite(adj, parts, degs)
    if len(comps) > 1:
        total = 0
        for comp in comps:
            k = comp.bit_count()
            if k == 1:
                total += 1
            elif k <= 22:
                verts = []
                mm = comp
                while mm:
                    b = mm & -mm
                    verts.append(b.bit_length() - 1)
                    mm ^= b
                total += alpha(_extract(adj, comp, verts), k, True)
            else:
                total += _alpha_mask(adj, comp, degs, order)
        return total
    return _alpha_mask(adj, full, degs, order)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    toks = data.split()
    nums = list(map(TOKENS.get, toks))
    answers = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        if m is None:
            m = int(toks[i + 1])
        i += 2
        adj = [0] * n
        ev = nums[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(ev[::2], ev[1::2]):
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        answers.append(str(n - alpha(adj, n)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
