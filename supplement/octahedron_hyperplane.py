"""Octahedron (vertices 2..7, non-edges 27,36,45) with weights on the hyperplane w23+w24+w34 = 0 of K_oct:
all critical points in M_{0,6}, by exact elimination.  Gauge y7=oo, y2=0, y3=1; unknowns a=y4, b=y5, c=y6."""
import sympy as sp, sys
a, b, c = sp.symbols('a b c')
w24, w34, s46, s25, s56 = sp.symbols('w24 w34 s46 s25 s56')
generic = '--generic' in sys.argv
if generic:
    # full K_oct (6 parameters): drop the hyperplane; w23 free
    w23 = sp.symbols('w23')
else:
    w23 = -w24 - w34
s26 = -w23 - w24 - s25
# conservation at 3,4,5,6,7 determines s37,s47,s57,s67 and one relation
s35 = sp.symbols('s35')
s37 = -w23 - w34 - s35; s47 = -w24 - w34 - s46; s57 = -s25 - s35 - s56; s67 = -s26 - s46 - s56
rel = sp.expand(s37 + s47 + s57 + s67)
s35v = sp.solve(rel, s35)[0]
s35 = s35v
E4 = w24 / a + w34 / (a - 1) + s46 / (a - c)
E5 = s25 / b + s35 / (b - 1) + s56 / (b - c)
E6 = s26 / c + s46 / (c - a) + s56 / (c - b)
csol = sp.solve(sp.together(E4).as_numer_denom()[0], c)
assert len(csol) == 1; cs = sp.factor(csol[0])
bsol = sp.solve(sp.together(E6.subs(c, cs)).as_numer_denom()[0], b)
assert len(bsol) == 1; bs = sp.factor(bsol[0])
num, den = sp.fraction(sp.together(E5.subs({b: bs, c: cs})))
N = sp.factor(num)
print('c =', cs); print('b =', bs)
print('numerator of E5 in a, factored:'); 
for f, e in sp.factor_list(N)[1]:
    print('   degree in a: %d, exponent %d :' % (sp.degree(f, a) if f.has(a) else 0, e), f if len(str(f)) < 400 else str(f)[:400] + '...')
