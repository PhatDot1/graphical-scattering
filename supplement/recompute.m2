-- recompute.m2  --  Macaulay2 script.  NOT EXECUTED by its author (no Macaulay2 on the machine
-- where it was written); it has never been run and may need small syntax fixes.
--
-- For the three claimed counterexamples to BBFSZ Conjecture 8.3 (arXiv:2511.07316) and each of
-- their 37 one-edge extensions it computes the degree of the saturated critical ideal
--     ( numerators of dL_G/dx_i , i not in gauge ) : ( prod_{i<j} (x_i - x_j) )^infinity
-- for a random s in K_G, gauge x_a = 0, x_b = 1, x_c = infinity (terms with x_c are dropped).
-- For generic s this degree is the ML degree mu(G).
-- Expected (from an independent Giac computation, see RESULTS.md):
--     mu = 1 for F4, A2, C2 and mu >= 2 for all 37 extensions.
-- IMPORTANT: s must be generic.  Small integers are often NOT generic (a relation such as
-- s_ij + s_ik = 0 lowers the count), so s is drawn from a large range.  A degree obtained at
-- one s is a LOWER bound for mu when all solutions are simple; run several trials.
-- Usage:   M2 --script recompute.m2

n = 8;
graphs = {
  "F4" => {{0,3},{0,4},{0,5},{0,6},{0,7},{1,3},{1,4},{1,5},{1,6},{2,3},{2,4},{2,5},{2,6},{3,4},{3,7},{4,7}},
  "A2" => {{0,2},{0,3},{0,4},{0,6},{0,7},{1,2},{1,3},{1,4},{1,6},{1,7},{2,3},{2,4},{2,5},{3,4},{5,6},{5,7}},
  "C2" => {{0,1},{0,2},{0,3},{0,4},{1,2},{1,3},{1,5},{2,4},{2,5},{3,6},{3,7},{4,6},{4,7},{5,6},{5,7}} };

nonEdges = E -> select(subsets(toList(0..n-1), 2), e -> not member(e, E));

randomS = (E, kk) -> (
    M := matrix(kk, apply(n, v -> apply(E, e -> if member(v, e) then 1 else 0)));
    K := gens ker M;                                   -- columns span K_G
    c := matrix(kk, apply(numColumns K, i -> {random(1, 10^6)}));
    flatten entries (K * c));

-- returns (degree of saturated ideal, all solutions simple?)
muDegree = (E, kk, gauge) -> (
    (a, b, c) := gauge;
    s := randomS(E, kk);
    if any(s, v -> v == 0) then return muDegree(E, kk, gauge);
    S := new MutableHashTable;
    scan(#E, i -> (S#(E#i) = s#i; S#(reverse(E#i)) = s#i));
    R := kk[x_0..x_(n-1)];
    X := i -> if i == a then 0_R else if i == b then 1_R else R_i;
    unk := select(toList(0..n-1), i -> i != a and i != b and i != c);
    nb := i -> select(toList(0..n-1), j -> j != c and S#?{i,j});
    eqs := apply(unk, i -> sum(nb i, j -> S#{i,j} * product(select(nb i, k -> k != j), k -> X i - X k)));
    fin := select(toList(0..n-1), i -> i != c);
    prs := select(subsets(fin, 2), q -> set q =!= set {a, b});
    J := ideal(eqs) + ideal(R_a, R_b - 1, R_c);       -- pin the gauge variables
    scan(prs, q -> J = saturate(J, X(q#0) - X(q#1)));
    if J == ideal(1_R) then return (0, true);
    if dim J != 0 then return (-1, false);
    jac := det submatrix(jacobian matrix {eqs}, unk, );   -- rows = d/dx_u, u unknown
    (degree J, (J + ideal(jac)) == ideal(1_R)));

gauge = (0, 1, 2);        -- any three vertices are allowed
fields = {ZZ/32003, ZZ/1000003, ZZ/2147483629, QQ};   -- drop QQ if it is slow
trials = 2;

scan(graphs, g -> (
    name := g#0; E := g#1;
    cases := {(name, E)} | apply(nonEdges E, e -> (name | "+" | toString(e#0) | toString(e#1), sort(E | {e})));
    scan(cases, cs -> (
        res := flatten apply(fields, kk -> apply(trials, t -> muDegree(cs#1, kk, gauge)));
        << cs#0 << "  edges=" << #(cs#1) << "  (degree, simple) per trial: " << toString res
           << "   max degree = " << max apply(res, r -> r#0) << endl << flush))));
