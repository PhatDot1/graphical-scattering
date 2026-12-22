"""Exhaustive search over families of n-3 distinct 4-subsets Q_1..Q_{n-3} of [n] whose edge union
has exactly 3n-6 edges.  For each family record:
  indep : the 2-dimensional kinematic spaces K_{K_4(Q_i)} are linearly independent (rank 2(n-3), mod P)
  hall  : |union_{i in I} Q_i| >= |I|+3 for every nonempty subfamily I
  tree  : the union graph is a 3-tree
  leaf  : some vertex lies in exactly one Q_i
Usage: python quad_search.py n
"""
import sys, itertools, json, time

P = 2147483629


def rank_mod(rows, p=P):
    rows = [r[:] for r in rows]
    rk = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = None
        for i in range(rk, len(rows)):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], p - 2, p)
        rows[rk] = [(x * inv) % p for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][c] % p:
                f = rows[i][c]
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def is_3tree(n, edges):
    adj = {v: set() for v in range(n)}
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    alive = set(range(n))
    while len(alive) > 4:
        found = False
        for v in list(alive):
            nb = adj[v]
            if len(nb) == 3:
                a, b, c = sorted(nb)
                if b in adj[a] and c in adj[a] and c in adj[b]:
                    for w in nb:
                        adj[w].discard(v)
                    alive.discard(v); adj[v] = set(); found = True
                    break
        if not found:
            return False
    return all(len(adj[v]) == 3 for v in alive)


def main(n):
    t0 = time.time()
    pairs = list(itertools.combinations(range(n), 2))
    eidx = {e: i for i, e in enumerate(pairs)}
    quads = list(itertools.combinations(range(n), 4))
    qmask = []
    for q in quads:
        m = 0
        for e in itertools.combinations(q, 2):
            m |= 1 << eidx[e]
        qmask.append(m)
    vmask = [sum(1 << v for v in q) for q in quads]
    k = n - 3
    target = 3 * n - 6
    stats = dict(n=n, families=0, indep=0, indep_tree=0, indep_nontree=0, indep_hall=0,
                 indep_hall_nontree=0, indep_noleaf=0, dep=0, dep_tree=0, nodes=0)
    examples = []
    # symmetry: require the family, as a sorted list, to contain a quad with vertex 0 first (no loss:
    # we enumerate all families anyway; counts are labelled counts)
    nq = len(quads)

    def kvecs(q):
        a, b, c, d = q
        v1 = [0] * len(pairs); v2 = [0] * len(pairs)
        v1[eidx[(a, b)]] = 1; v1[eidx[(c, d)]] = 1; v1[eidx[(a, c)]] = -1; v1[eidx[(b, d)]] = -1
        v2[eidx[(a, b)]] = 1; v2[eidx[(c, d)]] = 1; v2[eidx[(a, d)]] = -1; v2[eidx[(b, c)]] = -1
        return [v1, v2]

    def leaf(chosen):
        stats['families'] += 1
        fam = [quads[i] for i in chosen]
        rows = []
        for q in fam:
            rows += kvecs(q)
        indep = rank_mod(rows) == 2 * k
        em = 0
        for i in chosen:
            em |= qmask[i]
        edges = [pairs[i] for i in range(len(pairs)) if em >> i & 1]
        tree = is_3tree(n, edges)
        if not indep:
            stats['dep'] += 1
            stats['dep_tree'] += tree
            return
        stats['indep'] += 1
        hall = True
        for r in range(1, k + 1):
            for I in itertools.combinations(chosen, r):
                vm = 0
                for i in I:
                    vm |= vmask[i]
                if bin(vm).count('1') < r + 3:
                    hall = False
                    break
            if not hall:
                break
        cnt = [0] * n
        for q in fam:
            for v in q:
                cnt[v] += 1
        hasleaf = 1 in cnt
        stats['indep_tree'] += tree
        stats['indep_nontree'] += (not tree)
        stats['indep_hall'] += hall
        stats['indep_hall_nontree'] += (hall and not tree)
        stats['indep_noleaf'] += (not hasleaf)
        if (not tree or not hasleaf) and len(examples) < 50:
            examples.append(dict(family=fam, hall=hall, tree=tree, leaf=hasleaf))

    def dfs(start, chosen, em, vm):
        stats['nodes'] += 1
        if len(chosen) == k:
            if bin(em).count('1') == target and bin(vm).count('1') == n:
                leaf(chosen)
            return
        need = k - len(chosen)
        for i in range(start, nq - need + 1):
            e2 = em | qmask[i]
            if bin(e2).count('1') > target:
                continue
            chosen.append(i)
            dfs(i + 1, chosen, e2, vm | vmask[i])
            chosen.pop()

    if len(sys.argv) > 2 and sys.argv[2] == 'first0':
        # up to relabelling every family contains {0,1,2,3}, which is then its first member
        stats['mode'] = 'first quad fixed to {0,1,2,3}'
        dfs(1, [0], qmask[0], vmask[0])
    else:
        dfs(0, [], 0, 0)
    stats['seconds'] = round(time.time() - t0, 1)
    print(json.dumps(stats))
    for ex in examples:
        print(json.dumps(ex))


if __name__ == '__main__':
    main(int(sys.argv[1]))
