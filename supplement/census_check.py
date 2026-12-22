"""Standalone check of the census of copious graphs on n = 5..9 vertices (Python standard library only).

Input, in the folder census/ :  graph{n}.g6 (all graphs on n vertices, graph6 format) and census{n}.jsonl,
one record per graph of minimum degree >= 3:
    {i, m, st: 'mu>=2', cert: [p, s, x0, x1]}       two critical points over one s in K_G(F_p)
    {i, m, st: 'mu1',   proof: [v1, ..., terminal]}  star-triangle elimination sequence (null for three graphs)
    {i, m, st: 'noncopious', why}                    verdict of a randomised test; NOT checked here

What is verified, rigorously, for every record:
  mu>=2 : both points are nondegenerate critical points with rank S_G = kappa + n - 3, and no edge is forced
          zero.  Hence G is copious and mu(G) >= 2.
  mu1   : (a) the elimination sequence is replayed in exact rational arithmetic (N <= 1); records with
          proof = null are listed and left to prove.py;  (b) a nondegenerate critical point of maximal rank
          over F_P is constructed here (random x, s in ker S_G(x)), and no edge is forced zero.  Hence G is
          copious and mu(G) = 1.
  dense : for every copious graph with at least 3n - 5 edges a vertex v is found such that G - v is copious,
          by constructing a point as in (b) for G - v.
Nothing is verified for 'noncopious' records; they are only counted.

Run:  python census_check.py 9 [processes]      resumable: finished chunks are stored in census_check_{n}.json
"""
import sys, json, os, random, collections, multiprocessing as mp
from verify import inv, rank_mod, kappa, critical_ok, check_elimination, is_prime

P = 2147483629
HERE = os.path.dirname(os.path.abspath(__file__))

def g6_decode(line):
    b = [ord(ch) - 63 for ch in line.strip()]
    n = b[0]; bits = []
    for x in b[1:]: bits += [(x >> s) & 1 for s in (5, 4, 3, 2, 1, 0)]
    E = []; k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]: E.append((i, j))
            k += 1
    return n, E

def smat(n, E, x, p):
    S = [[0] * len(E) for _ in range(2 * n)]
    for k, (i, j) in enumerate(E):
        S[i][k] = S[j][k] = 1; d = inv(x[i] - x[j], p); S[n + i][k] = d; S[n + j][k] = -d % p
    return S

def nullspace(M, p):
    M = [[v % p for v in r] for r in M]; piv = []; r = 0; nc = len(M[0])
    for c in range(nc):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None: continue
        M[r], M[k] = M[k], M[r]; iv = inv(M[r][c], p); M[r] = [a * iv % p for a in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    out = []
    for fc in [c for c in range(nc) if c not in piv]:
        v = [0] * nc; v[fc] = 1
        for k, pc in enumerate(piv): v[pc] = -M[k][fc] % p
        out.append(v)
    return out

def no_forced_zero(n, E):
    k = kappa(n, E)
    return all(kappa(n, E[:c] + E[c + 1:]) == k for c in range(len(E)))

def copious_point(n, E, seed, tries=4):
    """Construct the data of Lemma 2.4 with k = 1 and check that no edge is forced zero.  True is rigorous."""
    deg = [0] * n
    for i, j in E: deg[i] += 1; deg[j] += 1
    if min(deg) < 3 or not no_forced_zero(n, E): return False
    target = kappa(n, E) + n - 3
    if target >= len(E): return False
    rng = random.Random(seed)
    for _ in range(tries):
        x = rng.sample(range(1, P), n); S = smat(n, E, x, P)
        ker = nullspace(S, P)
        if len(E) - len(ker) != target or not ker: continue
        s = [0] * len(E)
        for v in ker:
            c = rng.randrange(1, P); s = [(a + c * b) % P for a, b in zip(s, v)]
        if critical_ok(n, E, P, s, x): return True
    return False

def check(args):
    n, i, E, d = args; st = d['st']; r = {'i': i, 'm': len(E), 'st': st}
    if len(E) != d['m']: r['bad'] = 'edge count'; return r
    if st == 'noncopious': r['why'] = d.get('why'); return r
    if st == 'mu>=2':
        p, s, x0, x1 = d['cert']; k = kappa(n, E) + n - 3
        ok = is_prime(p) and [c % p for c in x0] != [c % p for c in x1] and [c % p for c in x0[:3]] == [c % p for c in x1[:3]]
        ok = ok and critical_ok(n, E, p, s, x0) and critical_ok(n, E, p, s, x1)
        ok = ok and rank_mod(smat(n, E, x0, p), p) == k and rank_mod(smat(n, E, x1, p), p) == k and no_forced_zero(n, E)
        if not ok: r['bad'] = 'mu>=2 certificate rejected'
    elif st == 'mu1':
        if d.get('proof') is None: r['noproof'] = True
        elif not check_elimination(n, E, d['proof']): r['bad'] = 'elimination rejected'
        if not copious_point(n, E, i): r['bad'] = 'no copious point found'
    else: r['bad'] = 'unknown status'
    if len(E) >= 3 * n - 5 and 'bad' not in r:
        r['del'] = False
        for v in range(n):
            E2 = [(a - (a > v), b - (b > v)) for a, b in E if v not in (a, b)]
            if copious_point(n - 1, E2, 1000 * i + v): r['del'] = True; break
    return r

def main():
    n = int(sys.argv[1]); procs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    lines = open(os.path.join(HERE, 'census', 'graph%d.g6' % n)).read().split()
    recs = [json.loads(l) for l in open(os.path.join(HERE, 'census', 'census%d.jsonl' % n))]
    recs.sort(key=lambda d: d['i'])
    assert len({d['i'] for d in recs}) == len(recs)
    universe = 0
    for l in lines:
        _, E = g6_decode(l); deg = [0] * n
        for a, b in E: deg[a] += 1; deg[b] += 1
        universe += min(deg) >= 3
    out = os.path.join(HERE, 'census_check_%d.json' % n)
    done = {r['i']: r for r in json.load(open(out))} if os.path.exists(out) else {}
    todo = [(n, d['i'], g6_decode(lines[d['i']])[1], d) for d in recs if d['i'] not in done]
    with mp.Pool(procs) as pool:
        for k, r in enumerate(pool.imap_unordered(check, todo, chunksize=50)):
            done[r['i']] = r
            if (k + 1) % 4000 == 0 or k + 1 == len(todo):
                json.dump(list(done.values()), open(out, 'w')); print('   checked %d of %d' % (len(done), len(recs)), flush=True)
    R = list(done.values()); c = collections.Counter(r['st'] for r in R)
    bad = [r for r in R if 'bad' in r]; cop = [r for r in R if r['st'] != 'noncopious']
    dense = [r for r in cop if r['m'] >= 3 * n - 5]; mu1 = [r for r in R if r['st'] == 'mu1']
    print('n=%d: graphs of minimum degree >= 3: %d; records: %d' % (n, universe, len(R)))
    print('   copious (certified): %d   mu>=2 (certified): %d   mu=1: %d   not copious (randomised, unchecked): %d %s'
          % (len(cop), c['mu>=2'], c['mu1'], c['noncopious'], dict(collections.Counter(r.get('why') for r in R if r['st'] == 'noncopious'))))
    comb = 0
    for d in recs:
        if d['st'] == 'noncopious':
            E = g6_decode(lines[d['i']])[1]; comb += len(E) <= kappa(n, E) + n - 3 or not no_forced_zero(n, E)
    print('   not copious with a combinatorial proof (forced-zero edge or at most kappa+n-3 edges): %d of %d' % (comb, c['noncopious']))
    print('   mu=1 with elimination proof replayed: %d; without proof in the record (see prove.py): %s'
          % (sum(1 for r in mu1 if not r.get('noproof')), sorted((r['i'], r['m']) for r in mu1 if r.get('noproof'))))
    print('   mu=1 by number of edges: %s' % dict(sorted(collections.Counter(r['m'] for r in mu1).items())))
    print('   copious with >= 3n-5 = %d edges: %d; with a certified copious vertex deletion: %d; with mu=1: %d'
          % (3 * n - 5, len(dense), sum(1 for r in dense if r.get('del')), sum(1 for r in dense if r['st'] == 'mu1')))
    print('   rejected records: %d %s' % (len(bad), bad[:5]))
    print('PASS' if not bad and universe == len(R) and all(r.get('del') for r in dense) else 'FAIL')

if __name__ == '__main__':
    main()
