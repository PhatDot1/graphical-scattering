"""Exact proof that N(G) <= 1 for three graphs on 9 vertices (graphical scattering equations).

Self-contained; Python 3 standard library only; exact rational arithmetic (fractions.Fraction).
Run:  python prove.py            (writes nothing; prints the proof trace; exit code 0 iff all three are proved)

State (V, W): a vertex set V and a linear space W of weight vectors on ALL pairs of V, every element of which
satisfies momentum conservation at every vertex of V.  N(V, W) = number of critical points on M_{0,V} of
L = sum s_ij log(x_i - x_j) for generic s in W.

Step E (star-triangle elimination, Lemma E): if exactly three pairs va, vb, vc at v are not identically zero on W,
    N(V, W) <= N(V - v, pi_v(W)),  pi_v: s_ab -= s_vc, s_ac -= s_vb, s_bc -= s_va.
Step D (hub decoupling, Lemma D of RESULT.md): if H is a 3-subset of V and no pair between two different blocks
    A_1, ..., A_k of a partition of V - H is supported on W, then
    N(V, W) <= prod_i N(A_i + H, rho_i(W)),
    where rho_i(s) keeps the weights of the pairs meeting A_i and replaces the three weights inside H by the unique
    values restoring momentum conservation at the three vertices of H:
    t_ab = (c_a + c_b - c_c)/2 with c_h = - sum_{v in A_i} s_vh.
Terminal T: |V| = 4 and W != 0  =>  N(V, W) <= 1.

Every step is checked here by exact linear algebra on a basis of W: the supports, the three-pair condition,
momentum conservation of every tracked space, and the absence of supported pairs between blocks.
"""
from fractions import Fraction as Fr
import itertools, sys

GRAPHS = {
    'G17': "0-3 1-4 2-4 1-5 2-5 0-6 1-6 2-6 3-6 0-7 3-7 4-7 5-7 0-8 1-8 2-8 3-8",
    'G18': "0-3 1-4 2-4 1-5 2-5 0-6 1-6 2-6 3-6 0-7 3-7 4-7 5-7 0-8 3-8 4-8 5-8 6-8",
    'G19': "0-3 1-4 2-4 1-5 2-5 0-6 1-6 2-6 3-6 0-7 1-7 2-7 3-7 0-8 3-8 4-8 5-8 6-8 7-8",
}

def rref(rows):
    rows = [r[:] for r in rows]; r = 0; piv = []
    C = len(rows[0]) if rows else 0
    for c in range(C):
        k = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if k is None: continue
        rows[r], rows[k] = rows[k], rows[r]
        iv = 1 / rows[r][c]; rows[r] = [x * iv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]; rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv.append(c); r += 1
    return rows[:r], piv

def nullspace(M, C):
    R, piv = rref(M) if M else ([], [])
    out = []
    for fc in (c for c in range(C) if c not in piv):
        v = [Fr(0)] * C; v[fc] = Fr(1)
        for k, pc in enumerate(piv): v[pc] = -R[k][fc]
        out.append(v)
    return out

class State:
    """verts: sorted tuple; pairs: all pairs of verts; basis: list of weight vectors indexed like pairs (RREF)."""
    def __init__(self, verts, basis_dicts):
        self.verts = tuple(sorted(verts))
        self.pairs = list(itertools.combinations(self.verts, 2))
        self.idx = {p: k for k, p in enumerate(self.pairs)}
        rows = [[Fr(d.get(p, 0)) for p in self.pairs] for d in basis_dicts]
        self.basis, _ = rref(rows) if rows else ([], [])
        self.check_conservation()
    def key(self, a, b): return self.idx[(min(a, b), max(a, b))]
    def support(self): return [p for k, p in enumerate(self.pairs) if any(b[k] != 0 for b in self.basis)]
    def nbrs(self, v): return [p[0] if p[1] == v else p[1] for p in self.support() if v in p]
    def dicts(self): return [{p: b[k] for k, p in enumerate(self.pairs)} for b in self.basis]
    def check_conservation(self):
        for b in self.basis:
            for v in self.verts:
                assert sum(b[self.key(v, u)] for u in self.verts if u != v) == 0, 'momentum conservation fails'
    def dim(self): return len(self.basis)

def kinematic_state(n, E):
    M = [[Fr(0)] * len(E) for _ in range(n)]
    for c, (i, j) in enumerate(E): M[i][c] = Fr(1); M[j][c] = Fr(1)
    return State(range(n), [{e: v[c] for c, e in enumerate(E)} for v in nullspace(M, len(E))])

def step_E(S, v):
    nb = S.nbrs(v)
    if len(nb) != 3: return None
    a, b, c = nb; out = []
    for d in S.dicts():
        g = lambda x, y: d[(min(x, y), max(x, y))]
        e = {p: w for p, w in d.items() if v not in p}
        e[(min(a, b), max(a, b))] -= g(v, c); e[(min(a, c), max(a, c))] -= g(v, b); e[(min(b, c), max(b, c))] -= g(v, a)
        out.append(e)
    return State([u for u in S.verts if u != v], out)

def components(S, H):
    rest = [v for v in S.verts if v not in H]; sup = set(S.support()); comp = []; seen = set()
    for v in rest:
        if v in seen: continue
        stack = [v]; cur = {v}
        while stack:
            x = stack.pop()
            for y in rest:
                if y not in cur and (min(x, y), max(x, y)) in sup: cur.add(y); stack.append(y)
        seen |= cur; comp.append(sorted(cur))
    return comp

def step_D(S, H, A):
    """rho_A(W) on the vertex set A + H."""
    a, b, c = H; out = []
    for d in S.dicts():
        g = lambda x, y: d[(min(x, y), max(x, y))]
        e = {p: w for p, w in d.items() if (p[0] in A or p[1] in A) and all(x in A or x in H for x in p)}
        cs = {h: -sum(g(v, h) for v in A) for h in H}
        for x, y, z in ((a, b, c), (a, c, b), (b, c, a)):
            e[(min(x, y), max(x, y))] = (cs[x] + cs[y] - cs[z]) / 2
        out.append(e)
    return State(list(A) + list(H), out)      # the constructor asserts conservation at every vertex

def bound(S, depth=0, log=print):
    """Returns True if N(S) <= 1 is proved by steps E, D and terminal T; prints the trace of the successful branch."""
    ind = '   ' * depth
    if S.dim() == 0: return False
    if len(S.verts) == 4:
        log(ind + 'T: 4 vertices %s, dim W = %d != 0  =>  N <= 1' % (list(S.verts), S.dim())); return True
    for v in S.verts:
        T = step_E(S, v)
        if T is None: continue
        buf = []
        if bound(T, depth + 1, buf.append):
            log(ind + 'E: eliminate %d (supported pairs to %s)  ->  vertices %s, dim W = %d, support %s'
                % (v, S.nbrs(v), list(T.verts), T.dim(), fmt(T.support())))
            for l in buf: log(l)
            return True
    if len(S.verts) >= 6:
        for H in itertools.combinations(S.verts, 3):
            comp = components(S, H)
            if len(comp) < 2: continue
            subs = [step_D(S, H, A) for A in comp]; bufs = [[] for _ in comp]
            if all(bound(T, depth + 1, bf.append) for T, bf in zip(subs, bufs)):
                log(ind + 'D: hubs %s separate the blocks %s (no supported pair between blocks: checked)' % (list(H), comp))
                for A, T, bf in zip(comp, subs, bufs):
                    log(ind + ' block %s + hubs: vertices %s, dim rho(W) = %d, support %s' % (A, list(T.verts), T.dim(), fmt(T.support())))
                    for l in bf: log(l)
                return True
    return False

def fmt(sup): return ' '.join('%d-%d' % p for p in sup)

if __name__ == '__main__':
    ok = True
    for name, s in GRAPHS.items():
        E = [tuple(sorted(map(int, e.split('-')))) for e in s.split()]
        S = kinematic_state(9, E)
        print('%s: %d edges, dim K_G = %d' % (name, len(E), S.dim()))
        r = bound(S, 1)
        print('   RESULT %s: %s\n' % (name, 'N(G) <= 1 PROVED' if r else 'no proof found'))
        ok &= r
    # control: the method must not prove N <= 1 for graphs with known mu >= 2
    controls = {'octahedron (mu=2)': (6, "0-2 0-3 0-4 0-5 1-2 1-3 1-4 1-5 2-4 2-5 3-4 3-5"),
                'K5 (mu=2)': (5, "0-1 0-2 0-3 0-4 1-2 1-3 1-4 2-3 2-4 3-4"),
                'K6 (mu=6)': (6, ' '.join('%d-%d' % p for p in itertools.combinations(range(6), 2))),
                'K_{2,2,3}+2 edges = join(2K2, 3K1) with generic weights (N=4 expected)': (7, "0-3 1-2 0-4 0-5 0-6 3-4 3-5 3-6 1-4 1-5 1-6 2-4 2-5 2-6")}
    for name, (n, s) in controls.items():
        E = [tuple(sorted(map(int, e.split('-')))) for e in s.split()]
        r = bound(kinematic_state(n, E), 1, lambda *_: None)
        print('control %s: %s' % (name, 'WRONGLY PROVED' if r else 'not proved (as it must be)'))
        ok &= not r
    sys.exit(0 if ok else 1)
