"""Locate F4, A2, C2 and their one-edge extensions in the published table Data8.csv
(Zenodo 10.5281/zenodo.17629175) and print the published ML degrees.
Usage: uv run --with networkx python data_rows.py <path to Data8.csv>"""
import sys, itertools, csv
import networkx as nx

n = 8
def G(edges):
    g = nx.Graph(); g.add_nodes_from(range(n)); g.add_edges_from(edges); return g
F4 = [(i, j) for i in (0, 1, 2) for j in (3, 4, 5, 6)] + [(3, 4), (7, 0), (7, 3), (7, 4)]
A2 = [e for e in itertools.combinations(range(5), 2) if e != (0, 1)] + [(5, 2)] + [(u, v) for u in (6, 7) for v in (5, 0, 1)]
C2 = [(0, 1), (0, 2), (1, 2), (3, 0), (3, 1), (4, 0), (4, 2), (5, 1), (5, 2)] + [(u, v) for u in (6, 7) for v in (3, 4, 5)]

rows = []
with open(sys.argv[1], newline='') as f:
    r = csv.reader(f, delimiter=';'); next(r)
    for line in r:
        import re
        non = re.findall(r'[1-8][1-8]', line[1])
        non = {(int(t[0]) - 1, int(t[1]) - 1) for t in non}
        edges = [e for e in itertools.combinations(range(n), 2) if e not in non]
        assert len(edges) == int(line[3]), line
        rows.append((int(line[0]), G(edges), int(line[2])))
by_m = {}
for idx, g, mu in rows:
    by_m.setdefault(g.number_of_edges(), []).append((idx, g, mu))

def find(g):
    hits = [(idx, mu) for idx, h, mu in by_m.get(g.number_of_edges(), [])
            if sorted(d for _, d in h.degree()) == sorted(d for _, d in g.degree()) and nx.is_isomorphic(g, h)]
    return hits

for name, E in (('F4', F4), ('A2', A2), ('C2', C2)):
    assert len(set(map(frozenset, E))) == len(E)
    g = G(E)
    print(name, 'edges', g.number_of_edges(), 'rows (index, published mu):', find(g))
    for e in itertools.combinations(range(n), 2):
        if not g.has_edge(*e):
            print('   +%d%d' % e, find(G(E + [e])))
    sup = [(idx, mu) for m in by_m if m > g.number_of_edges() for idx, h, mu in by_m[m]
           if nx.algorithms.isomorphism.GraphMatcher(h, g).subgraph_is_monomorphic()]
    print('   proper supergraphs in table:', len(sup), 'min published mu:', min(mu for _, mu in sup))
