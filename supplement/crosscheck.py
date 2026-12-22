"""Independent exact cross-check (sympy, over the function field Q(t)) of the 7-vertex systems reached by prove.py.

Run:  uv run --with sympy python crosscheck.py      (log: out_crosscheck.txt)

For each graph: take the 7-vertex state (V, W) after the two eliminations, coordinates t_1..t_d on W, gauge the hubs
6, 7, 8 to 0, 1, infinity.  For each block {p, q}: the two equations at p and q involve x_p, x_q only.  We compute a
lex Groebner basis over Q(t_1..t_d) of  (num F_p, num F_q, 1 - z x_p x_q (x_p-1)(x_q-1)(x_p-x_q))  and read off the
number of solutions (dimension of the quotient).  This does not use Lemma E inside the blocks, nor the 4-vertex
terminal case.  Control: the same computation for generic weights (block = K5), which must give 2.
"""
import sys, itertools, time, sympy as sp
from prove import GRAPHS, kinematic_state, step_E, components, State
from fractions import Fraction as Fr

def block_count(dicts, p, q, hubs, log):
    d = len(dicts); t = sp.symbols('t1:%d' % (d + 1)); xp, xq, z = sp.symbols('xp xq z')
    def w(a, b):
        k = (min(a, b), max(a, b))
        return sum(sp.Rational(D[k].numerator, D[k].denominator) * tt for D, tt in zip(dicts, t))
    h0, h1, hinf = hubs
    Fp = w(p, q) / (xp - xq) + w(p, h0) / xp + w(p, h1) / (xp - 1)
    Fq = w(p, q) / (xq - xp) + w(q, h0) / xq + w(q, h1) / (xq - 1)
    # weights actually occurring; reparametrise by the independent linear forms to keep the function field small
    forms = [w(p, q), w(p, h0), w(p, h1), w(q, h0), w(q, h1)]
    M = sp.Matrix([[sp.diff(f, tt) for tt in t] for f in forms]); r = M.rank()
    u = sp.symbols('u1:%d' % (r + 1))
    piv = M.T.rref()[1]                      # independent forms
    sol = {}
    R, _ = M.T.rref()
    exprs = []
    for j in range(len(forms)):
        exprs.append(sum(R[i, j] * u[i] for i in range(r)))
    Fp = exprs[0] / (xp - xq) + exprs[1] / xp + exprs[2] / (xp - 1)
    Fq = exprs[0] / (xq - xp) + exprs[3] / xq + exprs[4] / (xq - 1)
    log('      weights (s_pq, s_p0, s_p1, s_q0, s_q1) = %s  [%d free parameters]' % (exprs, r))
    np_ = sp.numer(sp.together(Fp)); nq = sp.numer(sp.together(Fq))
    sat = 1 - z * xp * xq * (xp - 1) * (xq - 1) * (xp - xq)
    G = sp.groebner([np_, nq, sat], z, xp, xq, order='lex', domain=sp.QQ.frac_field(*u))
    lead = [sp.Poly(g, z, xp, xq).monoms(order='lex')[0] for g in G.exprs]
    # quotient dimension = number of standard monomials (finite iff a pure power of each variable is a leading term)
    bnd = [min((m[i] for m in lead if all(m[j] == 0 for j in range(3) if j != i)), default=None) for i in range(3)]
    if None in bnd: return None, lead
    cnt = sum(1 for e in itertools.product(*[range(b) for b in bnd]) if not any(all(e[i] >= m[i] for i in range(3)) for m in lead))
    return cnt, lead

if __name__ == '__main__':
    out = open('out_crosscheck.txt', 'a')
    def log(s):
        print(s); out.write(s + '\n'); out.flush()
    ok = True
    for name, s in GRAPHS.items():
        E = [tuple(sorted(map(int, e.split('-')))) for e in s.split()]
        S = kinematic_state(9, E)
        while len(S.verts) > 7:
            S = next(T for T in (step_E(S, v) for v in S.verts) if T is not None)
        H = (6, 7, 8); comp = components(S, H)
        log('%s: 7-vertex state %s, dim W = %d, blocks %s' % (name, list(S.verts), S.dim(), comp))
        for A in comp:
            assert len(A) == 2
            for hubs in ((6, 7, 8), (7, 8, 6)):
                t0 = time.time(); cnt, lead = block_count(S.dicts(), A[0], A[1], hubs, log)
                log('   block %s, hubs %s at (0, 1, inf): solutions over the function field = %s, leading monomials (z,xp,xq) %s, %.1fs'
                    % (A, hubs, cnt, lead, time.time() - t0))
                ok &= cnt == 1
    # control: generic K5 weights for the block
    gen = [{(0, 1): Fr(int(i == 0)), (0, 2): Fr(int(i == 1)), (0, 3): Fr(int(i == 2)), (1, 2): Fr(int(i == 3)), (1, 3): Fr(int(i == 4))} for i in range(5)]
    cnt, lead = block_count(gen, 0, 1, (2, 3, 4), log)
    log('control, block with five free weights (K5): solutions = %s (must be 2)' % cnt); ok &= cnt == 2
    log('CROSSCHECK ' + ('PASSED' if ok else 'FAILED'))
    sys.exit(0 if ok else 1)
