import os
import sys
sys.setrecursionlimit(10000)


class _Budget(Exception):
    pass


def greedy_alpha(adj, P):
    """Size of a greedy independent set: repeatedly take a vertex with
    the fewest neighbours still in play."""
    cnt = 0
    p = P
    while p:
        q = p
        bv = -1
        bs = 99
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            s = (adj[v] & p).bit_count()
            if s < bs:
                bs = s
                bv = v
                if s == 0:
                    break
            q ^= lsb
        cnt += 1
        p &= ~(adj[bv] | (1 << bv))
    return cnt


def alpha_bb(adj, P, best):
    """Maximum independent set by branch and bound.

    The candidate set is covered greedily by cliques; an independent
    set takes at most one vertex from each clique, so the number of
    cliques covering a prefix of the ordering bounds what that prefix
    can still add.  Cliques are ordered largest first, which makes
    the prefix bounds bite earlier.  Branching walks the ordering
    backwards: take the vertex (and drop its closed neighbourhood),
    then drop the vertex and move on.
    """
    closed = [a | (1 << v) for v, a in enumerate(adj)]
    nodes = [0]

    def expand(P, depth):
        nonlocal best
        nodes[0] += 1
        if nodes[0] > 350:
            raise _Budget
        segs = []
        append = segs.append
        un = P
        while un:
            seg = 0
            avail = un
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                seg |= lsb
                un ^= lsb
                avail &= adj[v]
            append(seg)
        segs.sort(key=int.bit_count, reverse=True)
        for ci in range(len(segs), 0, -1):
            if depth + ci <= best:
                return
            seg = segs[ci - 1]
            while seg:
                lsb = seg & -seg
                v = lsb.bit_length() - 1
                seg ^= lsb
                newP = P & ~closed[v]
                if newP:
                    expand(newP, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
                P ^= lsb

    if P:
        expand(P, 0)
    return best


def alpha_br(adj, P, need):
    """Maximum independent set by branch and reduce, used when the
    clique-cover bound is too weak (sparse cubic-like graphs).

    Reductions: isolated vertices are taken, a leaf is taken over its
    neighbour, and a degree-2 vertex is folded into its neighbours
    (or taken, if they are adjacent).  Otherwise branch on a vertex
    of maximum degree, with the clique-cover bound for pruning.
    Returns the exact alpha if it beats ``need``, else a value
    at most ``need``.
    """
    def rec(adj, P, need):
        add = 0
        while True:
            if not P:
                return add
            if P.bit_count() <= need - add:
                return need
            q = P
            minv = -1
            mind = 99
            maxv = -1
            maxd = -1
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                q ^= lsb
                d = (adj[v] & P).bit_count()
                if d < mind:
                    mind = d
                    minv = v
                if d > maxd:
                    maxd = d
                    maxv = v
            if mind == 0:
                q = P
                while q:
                    lsb = q & -q
                    v = lsb.bit_length() - 1
                    q ^= lsb
                    if adj[v] & P == 0:
                        add += 1
                        P ^= lsb
                continue
            if mind == 1:
                add += 1
                P &= ~((adj[minv] & P) | (1 << minv))
                continue
            if mind == 2:
                nb = adj[minv] & P
                lsb = nb & -nb
                a = lsb.bit_length() - 1
                b = (nb ^ lsb).bit_length() - 1
                if adj[a] >> b & 1:
                    add += 1
                    P &= ~(nb | (1 << minv))
                    continue
                # Fold minv, a, b into a's slot: the folded vertex is
                # adjacent to everything a or b touched.
                newadj = list(adj)
                merged = ((adj[a] | adj[b]) & P) & ~(
                    (1 << minv) | (1 << a) | (1 << b))
                w = merged
                while w:
                    l2 = w & -w
                    u = l2.bit_length() - 1
                    w ^= l2
                    newadj[u] = (adj[u] & ~((1 << minv) | (1 << b))) | (1 << a)
                newadj[a] = merged
                return add + 1 + rec(newadj, P & ~((1 << minv) | (1 << b)),
                                     need - add - 1)
            break
        # Split off a connected component if there is one.
        lsb = P & -P
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                l2 = f & -f
                nxt |= adj[l2.bit_length() - 1]
                f ^= l2
            frontier = nxt & P & ~comp
            comp |= frontier
        if comp != P:
            first = rec(adj, comp, -1)
            return add + first + rec(adj, P & ~comp, need - add - first)
        # Clique-cover bound.
        un = P
        col = 0
        while un:
            col += 1
            if add + col > need:
                break
            avail = un
            while avail:
                l2 = avail & -avail
                v = l2.bit_length() - 1
                un ^= l2
                avail &= adj[v]
        else:
            if add + col <= need:
                return need
        bit = 1 << maxv
        inc = 1 + rec(adj, P & ~(adj[maxv] | bit), need - add - 1)
        if add + inc > need:
            need = add + inc
        exc = rec(adj, P & ~bit, need - add)
        return add + (inc if inc > exc else exc)

    return max(rec(adj, P, need), need)


def bipartite_cover(adj, verts):
    """Min vertex cover of a bipartite component equals its maximum
    matching (Koenig).  Returns that size, or -1 if not bipartite."""
    colour = {}
    left = []
    for s in verts:
        if s in colour:
            continue
        colour[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            if colour[v] == 0:
                left.append(v)
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb ^= lsb
                c = colour.get(u, -1)
                if c < 0:
                    colour[u] = colour[v] ^ 1
                    stack.append(u)
                elif c == colour[v]:
                    return -1
    match_r = {}

    def augment(v, seen):
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if u in seen:
                continue
            seen.add(u)
            if u not in match_r or augment(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    size = 0
    for v in left:
        if augment(v, set()):
            size += 1
    return size


def solve_one(adj, n):
    """Min vertex cover size: split into components, solve each.
    Isolated vertices are never needed."""
    remaining = 0
    for v in range(n):
        if adj[v]:
            remaining |= 1 << v
    answer = 0
    while remaining:
        lsb = remaining & -remaining
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                l2 = f & -f
                nxt |= adj[l2.bit_length() - 1]
                f ^= l2
            frontier = nxt & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        verts = []
        c = comp
        while c:
            l2 = c & -c
            verts.append(l2.bit_length() - 1)
            c ^= l2
        bc = bipartite_cover(adj, verts)
        if bc >= 0:
            answer += bc
        else:
            best = greedy_alpha(adj, comp)
            try:
                best = alpha_bb(adj, comp, best)
            except _Budget:
                best = alpha_br(adj, comp, best)
            answer += len(verts) - best
    return answer


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    out = []
    if nums:
        i = 1
        for _ in range(nums[0]):
            n = nums[i]
            m = nums[i + 1]
            i += 2
            adj = [0] * n
            for _ in range(m):
                u = nums[i]
                v = nums[i + 1]
                i += 2
                adj[u] |= 1 << v
                adj[v] |= 1 << u
            out.append(str(solve_one(adj, n)))
    with open("/output/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
