"""Independent checker (Python standard library only; shares no code with the search scripts).

Input: certificates.json = list of records
  { name, n, edges,
    copious: {p, x, s},                 # point of V_G over F_p: s in K_G, all s_ij != 0, x critical, rank S_G(x) = kappa+n-3, Hessian invertible
    elimination: [v1, v2, ..., 'K4' | 'octahedron-hyperplane'],     # proves: at most one critical point for generic s
    extensions: [ {edge, p, s, x0, x1}, ... ] }                     # one per non-edge: two nondegenerate critical points of G+edge over one s
For each record it verifies: G is copious, mu(G) <= 1, and mu >= 2 for every copious graph containing G + e, for EVERY non-edge e.
Run:  python verify.py certificates.json            (prints PASS/FAIL per record)
      python verify.py certificates.json --mutate   (checks that corrupted certificates are rejected)
"""
import sys, json, itertools, copy
from fractions import Fraction

def is_prime(p): return p > 2 and all(p % q for q in range(2, int(p ** 0.5) + 1))
def inv(a, p): return pow(a % p, p - 2, p)

def rank_mod(M, p):
    M = [[v % p for v in r] for r in M]; rk = 0
    for c in range(len(M[0])):
        k = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if k is None: continue
        M[rk], M[k] = M[k], M[rk]; iv = inv(M[rk][c], p)
        for i in range(len(M)):
            if i != rk and M[i][c]:
                f = M[i][c] * iv % p; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[rk])]
        rk += 1
        if rk == len(M): break
    return rk

def kappa(n, E):
    """n minus number of bipartite connected components (rank of the vertex-edge incidence matrix over Q)."""
    adj = {v: [] for v in range(n)}
    for i, j in E: adj[i].append(j); adj[j].append(i)
    col = {}; bip = 0
    for v in range(n):
        if v in col: continue
        col[v] = 0; st = [v]; ok = True
        while st:
            u = st.pop()
            for w in adj[u]:
                if w not in col: col[w] = 1 - col[u]; st.append(w)
                elif col[w] == col[u]: ok = False
        bip += ok
    return n - bip

def critical_ok(n, E, p, s, x):
    """x in M_{0,n}(F_p), s in K_G(F_p), all n scattering equations hold, gauge-fixed Hessian (rows/cols 3..n-1) invertible."""
    if len(s) != len(E) or len(x) != n or len(set(v % p for v in x)) != n: return False
    for v in range(n):
        if sum(s[c] for c, e in enumerate(E) if v in e) % p: return False
    F = [0] * n; H = [[0] * n for _ in range(n)]
    for c, (i, j) in enumerate(E):
        d = inv(x[i] - x[j], p); F[i] = (F[i] + s[c] * d) % p; F[j] = (F[j] - s[c] * d) % p
        w = s[c] * d * d % p
        H[i][i] -= w; H[j][j] -= w; H[i][j] += w; H[j][i] += w
    if any(F): return False
    return rank_mod([r[3:] for r in H[3:]], p) == n - 3

def check_copious(n, E, c):
    p, x, s = c['p'], c['x'], c['s']
    if not is_prime(p) or any(v % p == 0 for v in s) or not critical_ok(n, E, p, s, x): return False
    S = [[0] * len(E) for _ in range(2 * n)]
    for k, (i, j) in enumerate(E):
        S[i][k] = S[j][k] = 1; d = inv(x[i] - x[j], p); S[n + i][k] = d; S[n + j][k] = -d % p
    return rank_mod(S, p) == kappa(n, E) + n - 3 < len(E)

def check_elimination(n, E, seq):
    pairs = list(itertools.combinations(range(n), 2)); ix = {q: k for k, q in enumerate(pairs)}
    # K_G over Q: nullspace of the incidence matrix
    M = [[Fraction(0)] * len(E) for _ in range(n)]
    for c, (i, j) in enumerate(E): M[i][c] = M[j][c] = Fraction(1)
    def rref(rows):
        rows = [r[:] for r in rows]; piv = []; r = 0
        for c in range(len(rows[0]) if rows else 0):
            k = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
            if k is None: continue
            rows[r], rows[k] = rows[k], rows[r]; rows[r] = [v / rows[r][c] for v in rows[r]]
            for i in range(len(rows)):
                if i != r and rows[i][c] != 0: rows[i] = [a - rows[i][c] * b for a, b in zip(rows[i], rows[r])]
            piv.append(c); r += 1
        return rows[:r], piv
    R, piv = rref(M); W = []
    for fc in [c for c in range(len(E)) if c not in piv]:
        v = [Fraction(0)] * len(E); v[fc] = Fraction(1)
        for k, pc in enumerate(piv): v[pc] = -R[k][fc]
        w = [Fraction(0)] * len(pairs)
        for c, e in enumerate(E): w[ix[tuple(sorted(e))]] = v[c]
        W.append(w)
    verts = list(range(n))
    for v in seq[:-1]:
        if v not in verts: return False
        nb = [u for u in verts if u != v and any(w[ix[tuple(sorted((u, v)))]] != 0 for w in W)]
        if len(nb) != 3: return False
        a, b, c = nb; key = lambda x, y: ix[tuple(sorted((x, y)))]
        for w in W:
            w[key(a, b)] -= w[key(v, c)]; w[key(a, c)] -= w[key(v, b)]; w[key(b, c)] -= w[key(v, a)]
            for u in verts:
                if u != v: w[key(u, v)] = Fraction(0)
        verts.remove(v)
    W, _ = rref(W)
    if seq[-1] == 'K4': return len(verts) == 4 and len(W) >= 1
    if seq[-1] == 'octahedron-hyperplane':
        sup = [q for q in itertools.combinations(verts, 2) if any(w[ix[q]] != 0 for w in W)]
        non = [q for q in itertools.combinations(verts, 2) if q not in sup]
        if len(verts) != 6 or len(W) != 5 or len(sup) != 12 or len({u for q in non for u in q}) != 6: return False
        for f in itertools.combinations(verts, 3):
            e3 = list(itertools.combinations(f, 2))
            if all(q in sup for q in e3) and all(sum(w[ix[q]] for q in e3) == 0 for w in W): return True
    return False

def check_record(r):
    n = r['n']; E = [tuple(sorted(e)) for e in r['edges']]
    if len(set(E)) != len(E): return 'bad edge list'
    if not check_copious(n, E, r['copious']): return 'copious certificate rejected'
    if not check_elimination(n, E, r['elimination']): return 'elimination rejected'
    non = [e for e in itertools.combinations(range(n), 2) if e not in set(E)]
    ext = {tuple(sorted(x['edge'])): x for x in r['extensions']}
    for e in non:
        if e not in ext: return 'no certificate for extension %s' % (e,)
        x = ext[e]; E2 = sorted(E + [e]); p = x['p']
        r0 = [c % p for c in x['x0']]; r1 = [c % p for c in x['x1']]  # compare as residues, not as integer lists
        if not is_prime(p) or r0 == r1 or r0[:3] != r1[:3]: return 'extension %s malformed' % (e,)
        if not (critical_ok(n, E2, p, x['s'], x['x0']) and critical_ok(n, E2, p, x['s'], x['x1'])): return 'extension %s rejected' % (e,)
        # both points lie in the locus where S_{G+e}(x) has maximal rank 2n-3 (so they are points of the main component,
        # and remain so for every supergraph): needs kappa(G+e) = n
        if kappa(n, E2) != n: return 'extension %s: G+e bipartite' % (e,)
        for xx in (x['x0'], x['x1']):
            S = [[0] * len(E2) for _ in range(2 * n)]
            for k, (i, j) in enumerate(E2):
                S[i][k] = S[j][k] = 1; d = inv(xx[i] - xx[j], p); S[n + i][k] = d; S[n + j][k] = -d % p
            if rank_mod(S, p) != 2 * n - 3: return 'extension %s: rank of S below 2n-3' % (e,)
    return 'PASS'

if __name__ == '__main__':
    recs = json.load(open(sys.argv[1])); allok = True
    for r in recs:
        res = check_record(r); allok &= res == 'PASS'
        print('%-8s n=%d edges=%d (3n-6=%d): %s' % (r['name'], r['n'], len(r['edges']), 3 * r['n'] - 6, res))
    if '--mutate' in sys.argv:
        r = recs[0]; bad = 0; muts = []
        m = copy.deepcopy(r); m['extensions'][0]['s'][0] = (m['extensions'][0]['s'][0] + 1) % m['extensions'][0]['p']; muts.append(('weight changed', m))
        m = copy.deepcopy(r); m['extensions'][0]['s'] = [(-v) % m['extensions'][0]['p'] for v in m['extensions'][0]['s']]; m['extensions'][0]['x1'][5] = (m['extensions'][0]['x1'][5] + 1); muts.append(('coordinate changed', m))
        m = copy.deepcopy(r); m['extensions'][0]['p'] += 2; muts.append(('prime changed', m))
        m = copy.deepcopy(r); m['extensions'][0]['x1'] = m['extensions'][0]['x0'][:]; muts.append(('equal points', m))
        m = copy.deepcopy(r); m['extensions'].pop(); muts.append(('extension missing', m))
        m = copy.deepcopy(r); m['elimination'] = m['elimination'][1:]; muts.append(('elimination step dropped', m))
        m = copy.deepcopy(r); m['edges'].append([0, 3] if [0, 3] not in m['edges'] else [0, 1]); muts.append(('edge added (n unchanged)', m))
        m = copy.deepcopy(r); m['copious']['s'][0] += 1; muts.append(('copious weight changed', m))
        for name, m in muts:
            try: res = check_record(m)
            except Exception as ex: res = 'exception ' + type(ex).__name__
            print('   mutation %-28s -> %s' % (name, res)); bad += res == 'PASS'
        allok &= bad == 0
    print('ALL PASS' if allok else 'FAILURE')
