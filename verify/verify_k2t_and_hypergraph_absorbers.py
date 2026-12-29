"""Verify finite absorber constructions and exact density/rank bounds:
1. F_4 18-vertex K_5^(3) polynomial suspension via full 2^18 subset zeta transform
   (ordinary max 319/15, both distinguished rooted maxima 310/13).
2. K_{2,3} two-block labelled trades on n=5..8 vertices, K_{6,6} transpose trade,
   and binary cycle-space rank / kernel dimension inequalities.
3. Alternating Euler-tour K_{2,3}-absorbers for C_12 at h=4, 6, 10 with exact
   Dinkelbach max-closure rooted densities (18/7, 30/13, 54/25) <= 2 + 2/(h-3).
4. Linear-width height-h strip star transformers for K_q (q=4..7, h=2,4,8):
   simplicity, d-regularity, bipartiteness, and d(d-1) disjoint identity paths.
Deterministic, standard-library only, single thread.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, product


def edge(*xs):
    assert len(xs) == len(set(xs))
    return frozenset(xs)


def shadow3(block_verts):
    return {edge(*s) for s in combinations(block_verts, 3)}


def disjoint_union(parts):
    out = set()
    for p in parts:
        assert not (out & p)
        out.update(p)
    return out


def verify_f4_k53_suspension() -> None:
    """Exact 2^18 subset zeta transform on the F_4 polynomial suspension for K_5^(3)."""
    mult = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
    P, N = set(), set()
    for a, b, c in product(range(4), range(4), range(2)):
        W = [4 * x + (a ^ mult[b][x] ^ mult[c][mult[x][x]]) for x in range(4)]
        P.add(edge(16 + c, *W))
        N.add(edge(17 - c, *W))
    H = disjoint_union(map(shadow3, P))
    assert H == disjoint_union(map(shadow3, N))
    assert not (P & N)
    assert len(P) == 32 and len(H) == 320

    R = edge(16, 0, 4, 8, 12)
    T_candidates = [T for T in N if T & R == edge(16, 0, 4)]
    assert len(T_candidates) == 1
    T = T_candidates[0]

    def mask(e):
        return sum(1 << x for x in e)

    E = [0] * (1 << 18)
    for e in H:
        E[mask(e)] = 1
    for i in range(18):
        bit = 1 << i
        for j in range(1 << 18):
            if j & bit:
                E[j] += E[j - bit]
    pop = [bin(j).count("1") for j in range(len(E))]

    ord_max = max(Q(E[j] - 1, pop[j] - 3) for j in range(len(E)) if pop[j] > 3)

    def rooted_max(block_set):
        m = mask(block_set)
        return max(
            Q(E[j] - 10, pop[j] - 5)
            for j in range(len(E))
            if (j & m) == m and j != m
        )

    rP = rooted_max(R)
    rN = rooted_max(T)
    assert ord_max == Q(319, 15)
    assert rP == Q(310, 13) and rN == Q(310, 13)
    print(
        f"[PASS] F_4 K_5^(3) suspension (v=18, e=320, vol=32): "
        f"ordinary_max={ord_max}, rooted_max_P={rP}, rooted_max_N={rN}"
    )


def verify_f2_grid_k53_suspension() -> None:
    """Exact 2^18 subset zeta transform on the 18-vertex F_2^2 x F_2^2 affine-coset
    suspension for K_5^(3) (24 blocks/sign, 240 edges, ordinary 239/15, rooted 230/13).
    """
    def idx(x, y):
        return 4 * x + y

    # 12 lines in F_2^2 x F_2^2: constant x, constant y, or constant x^y
    P_base = []
    for c in range(4):
        P_base.append(frozenset(idx(c, y) for y in range(4)))
        P_base.append(frozenset(idx(x, c) for x in range(4)))
        P_base.append(frozenset(idx(x, x ^ c) for x in range(4)))

    # 12 cosets of {0, a} x {0, a} for nonzero a in F_2^2
    N_base = []
    for a in (1, 2, 3):
        sub = {(0, 0), (0, a), (a, 0), (a, a)}
        seen_cosets = set()
        for x, y in product(range(4), range(4)):
            coset = frozenset(idx(x ^ dx, y ^ dy) for dx, dy in sub)
            if coset not in seen_cosets:
                seen_cosets.add(coset)
                N_base.append(coset)
    assert len(P_base) == 12 and len(N_base) == 12

    # Check pair coverage (72 pairs once each) and triple disjointness across all 24 base blocks
    pairs_P = disjoint_union({edge(*p) for p in combinations(B, 2)} for B in P_base)
    pairs_N = disjoint_union({edge(*p) for p in combinations(B, 2)} for B in N_base)
    assert pairs_P == pairs_N and len(pairs_P) == 72
    disjoint_union(shadow3(B) for B in P_base + N_base)

    # Suspend with apices 16, 17
    P = {B | {16} for B in P_base} | {B | {17} for B in N_base}
    N = {B | {17} for B in P_base} | {B | {16} for B in N_base}
    assert len(P) == 24 and len(N) == 24 and not (P & N)
    H = disjoint_union(map(shadow3, P))
    assert H == disjoint_union(map(shadow3, N)) and len(H) == 240

    # Verify 144 opposite pairs sharing exactly 3 vertices
    three_overlaps = sum(1 for A in P for B in N if len(A & B) == 3)
    assert three_overlaps == 144

    # Full 2^18 subset zeta transform
    def mask(s):
        return sum(1 << x for x in s)

    E = [0] * (1 << 18)
    for e in H:
        E[mask(e)] = 1
    for i in range(18):
        bit = 1 << i
        for j in range(1 << 18):
            if j & bit:
                E[j] += E[j - bit]
    pop = [bin(j).count("1") for j in range(len(E))]

    ord_max = max(Q(E[j] - 1, pop[j] - 3) for j in range(len(E)) if pop[j] > 3)
    assert ord_max == Q(239, 15)

    # Check rooted maximum equals 230/13 for EVERY one of the 48 blocks
    for B in P | N:
        m = mask(B)
        rmax = max(
            Q(E[j] - 10, pop[j] - 5)
            for j in range(len(E))
            if (j & m) == m and j != m
        )
        assert rmax == Q(230, 13)

    print(
        f"[PASS] F_2^2 x F_2^2 K_5^(3) suspension (v=18, e=240, vol=24, 144 3-overlaps): "
        f"ordinary_max={ord_max}, all 48 blocks rooted_max=230/13"
    )


def verify_loose_triangle_absorbers() -> None:
    """Build direct loose 3-cycle absorbers for r=3 on a 3-edge matching leave
    at chain lengths m=2, 4, 8 and certify exact rooted densities approaching 3/4.
    """
    expected = {2: Q(6, 7), 4: Q(4, 5), 8: Q(24, 31)}
    for m, exp_d in expected.items():
        # Leave L: 3 disjoint triples (0,1,2), (3,4,5), (6,7,8)
        L = [edge(0, 1, 2), edge(3, 4, 5), edge(6, 7, 8)]
        roots = set(range(9))
        nxt = 9

        def fresh():
            nonlocal nxt
            v = nxt
            nxt += 1
            return v

        # Terminal loose triangle on 3 new edges sharing 3 junction vertices
        j0, j1, j2 = fresh(), fresh(), fresh()
        T_edges = [
            edge(j0, j1, fresh()),
            edge(j1, j2, fresh()),
            edge(j2, j0, fresh()),
        ]
        # Verify terminal is a valid loose 3-cycle
        assert len(set().union(*T_edges)) == 6

        P_cycles = [frozenset(T_edges)]  # with-leave uses terminal triangle
        N_cycles = []
        abs_edges = set(T_edges)

        for idx in range(3):
            # Chain of m steps from L[idx] to T_edges[idx]
            seq = [L[idx]]
            for _ in range(m - 1):
                e_mid = edge(fresh(), fresh(), fresh())
                seq.append(e_mid)
                abs_edges.add(e_mid)
            seq.append(T_edges[idx])

            for s in range(m):
                X = sorted(seq[s])
                Y = sorted(seq[s + 1])
                c = fresh()
                e1 = edge(X[0], Y[0], c)
                e2 = edge(X[1], Y[1], c)
                abs_edges.add(e1)
                abs_edges.add(e2)
                # Left loose triangle uses seq[s], e1, e2; right uses seq[s+1], e1, e2
                cL = frozenset({seq[s], e1, e2})
                cR = frozenset({seq[s + 1], e1, e2})
                assert len(set().union(*cL)) == 6 and len(set().union(*cR)) == 6
                P_cycles.append(cL)
                N_cycles.append(cR)

        # Verify exact partitions and independent roots
        assert not any(e <= roots for e in abs_edges)
        assert disjoint_union(N_cycles) == abs_edges
        assert disjoint_union(P_cycles) == abs_edges | set(L)
        dens = exact_rooted_density(abs_edges, roots)
        assert dens == exp_d
        assert Q(3, 4) < dens <= Q(3, 4) + Q(9, 2 * m)

    print(
        "[PASS] Direct loose 3-cycle absorbers (r=3, m=2,4,8): "
        "exact rooted densities 6/7, 4/5, 24/31 -> 3/4"
    )


def k23_block(hubs, middles):
    assert len(set(hubs) | set(middles)) == 5
    return frozenset(edge(x, y) for x in hubs for y in middles)


def k23_paths(B):
    deg = Counter(x for e in B for x in e)
    hubs = edge(*(x for x, d in deg.items() if d == 3))
    return [(hubs, w) for w in set().union(*B) - hubs]


def f2_rank(cols):
    basis = {}
    for c in cols:
        vec = set(c)
        while vec:
            pivot = max(vec, key=lambda e: tuple(sorted(e)))
            if pivot not in basis:
                basis[pivot] = vec
                break
            vec ^= basis[pivot]
    return len(basis)


def check_k23_system(P, N, L):
    assert disjoint_union(P) == disjoint_union(N) | L
    assert not (disjoint_union(N) & L)
    pair = defaultdict(lambda: [set(), set()])
    for sign, parts in enumerate((P, N)):
        for B in parts:
            for h, w in k23_paths(B):
                pair[h][sign].add(w)
    groups, rows = [], []
    for h, (p_set, n_set) in pair.items():
        a, b = sorted(p_set - n_set), sorted(n_set - p_set)

        def item(w, s):
            return (frozenset(edge(x, w) for x in h), s, h)

        for x, y in zip(a, b):
            groups.append([item(x, 0), item(y, 1)])
        rem = a if len(a) > len(b) else b
        for i in range(min(len(a), len(b)), len(rem), 3):
            grp = [item(w, int(rem is b)) for w in rem[i : i + 3]]
            assert len(grp) == 3
            rows.append(grp)
    adj = defaultdict(set)
    owners = {}
    pinned = set()
    for G in groups + rows:
        for x in G:
            adj[x]
            for e in x[0]:
                if e in L:
                    pinned.add(x)
                elif e in owners:
                    y = owners.pop(e)
                    assert y[1] != x[1]
                    adj[x].add(y)
                    adj[y].add(x)
                else:
                    owners[e] = x
        if len(G) == 2:
            a, b = G
            adj[a].add(b)
            adj[b].add(a)
    assert not owners
    seen, drop = set(), set()
    pure_nodes = {x for G in rows for x in G}
    for x in adj:
        if x in seen:
            continue
        comp = set()
        stack = [x]
        while stack:
            y = stack.pop()
            if y not in comp:
                comp.add(y)
                stack.extend(adj[y])
        seen.update(comp)
        if not (comp & pinned):
            assert not (comp & pure_nodes) or len(comp & pure_nodes) >= 4
            if not (comp & pure_nodes):
                drop.update(comp)
    kept = [G for G in groups + rows if G[0] not in drop]
    cols = [G[0][0] ^ x[0] for G in kept for x in G[1:]]
    A_active = disjoint_union(x[0] for G in kept for x in G if x[1] == 1)
    R = f2_rank(cols)
    assert 4 * R >= 2 * len(A_active) + len(L)
    if L:
        roots = set().union(*L)
        U = set().union(*A_active) - roots
        assert 2 * len(A_active) >= 4 * len(U) + len(L) - 4
    return bool(rows)


def exact_rooted_density(edges, roots):
    """Dinkelbach iteration with integer max-closure min-cut oracle."""
    verts = set().union(*edges) - set(roots)
    d = Q(len(edges), len(verts))
    src, sink = "s", "t"
    while True:
        G = defaultdict(dict)
        a, b = d.numerator, d.denominator

        def arc(u, v, cap):
            G[u][v] = cap
            G[v][u] = 0

        for x in verts:
            arc(x, sink, a)
        inf = b * len(edges) + 1
        for e in edges:
            arc(src, e, b)
            for x in e & verts:
                arc(e, x, inf)
        while True:
            pred = {src: None}
            q = deque([src])
            while q and sink not in pred:
                u = q.popleft()
                for v, cap in G[u].items():
                    if cap and v not in pred:
                        pred[v] = u
                        q.append(v)
            if sink not in pred:
                break
            v, flow = sink, b
            while v != src:
                u = pred[v]
                flow = min(flow, G[u][v])
                v = u
            v = sink
            while v != src:
                u = pred[v]
                G[u][v] -= flow
                G[v][u] += flow
                v = u
        cut = verts & pred.keys()
        num = sum((e & verts) <= cut for e in edges)
        if b * num == a * len(cut):
            return d
        assert b * num > a * len(cut)
        d = Q(num, len(cut))


def verify_k23_trades_and_absorbers() -> None:
    expected_counts = {5: (0, 0), 6: (0, 0), 7: (105, 105), 8: (1260, 0)}
    for n in range(5, 9):
        V = set(range(n))
        blocks = [
            k23_block(h, m)
            for h in combinations(range(n), 2)
            for m in combinations(sorted(V - set(h)), 3)
        ]
        seen = defaultdict(list)
        total = with_pure = 0
        for a, b in combinations(blocks, 2):
            if a & b:
                continue
            H = a | b
            if len(set().union(*H)) != n:
                continue
            for neg in seen[H]:
                with_pure += int(check_k23_system((a, b), neg, set()))
                total += 1
            seen[H].append((a, b))
        assert (total, with_pure) == expected_counts[n]

    def tile(a, b):
        return [
            k23_block(a[i : i + 2], b[j : j + 3])
            for i in range(0, 6, 2)
            for j in (0, 3)
        ]

    assert check_k23_system(
        tile(list(range(6)), list(range(6, 12))),
        tile(list(range(6, 12)), list(range(6))),
        set(),
    )

    expected_dens = {4: Q(18, 7), 6: Q(30, 13), 10: Q(54, 25)}
    for steps, exp_d in expected_dens.items():
        X = list(range(12))
        it = iter(range(12, 100000))
        a, b = next(it), next(it)
        Y = [next(it) if i % 2 else (a if i % 4 == 0 else b) for i in range(12)]
        P, N, V = [], [], X
        for i in range(steps):
            W = V.copy()
            for j in range(i % 2, 12, 2):
                W[j] = next(it) if i < steps - 2 else Y[j]
                h = [V[j - 1], V[(j + 1) % 12]]
                z = [next(it), next(it)]
                P.append(k23_block(h, z + [V[j]]))
                N.append(k23_block(h, z + [W[j]]))
            V = W
        assert V == Y
        for j in (0, 3):
            P.append(k23_block([a, b], Y[1::2][j : j + 3]))
        edges_N = disjoint_union(N)
        assert not any(e <= set(X) for e in edges_N)
        L = {edge(X[j - 1], X[j]) for j in X}
        check_k23_system(P, N, L)
        dens = exact_rooted_density(edges_N, X)
        assert dens == exp_d
        assert 2 < dens <= 2 + Q(2, steps - 3)

    print(
        "[PASS] K_{2,3} trades (n=5..8 counts 0,0,105,1260; K_{6,6} transpose) "
        "and C_12 absorbers (h=4,6,10 densities 18/7, 30/13, 54/25)"
    )


def verify_linear_strip_transformers() -> None:
    """Verify linear-width strip bipartite graphs D_h for q=4..7, h=2,4,8."""
    checked = 0
    for q in range(4, 8):
        d = q - 1
        w = d * (d - 1)
        for h in (2, 4, 8):
            adj = defaultdict(set)
            color = {}

            def add_edge(u, v):
                assert u != v and v not in adj[u]
                adj[u].add(v)
                adj[v].add(u)

            for s in (0, 1):
                root = (s, 0, 0)
                color[root] = s
                for i in range(d):
                    v1 = (s, 1, i)
                    color[v1] = 1 - color[root]
                    add_edge(root, v1)
                    for j in range(d - 1):
                        v2 = (s, 2, i * (d - 1) + j)
                        color[v2] = 1 - color[v1]
                        add_edge(v1, v2)
                for lvl in range(3, h + 1):
                    deg_step = (d - 1) if (lvl % 2 == 1) else 1
                    for u_idx in range(w):
                        u = (s, lvl - 1, u_idx)
                        for shift in range(deg_step):
                            v_idx = (u_idx + shift) % w
                            v = (s, lvl, v_idx)
                            color[v] = 1 - color[u]
                            add_edge(u, v)

            cross_deg = 1 if (h % 2 == 1) else (d - 1)
            for u_idx in range(w):
                u = (0, h, u_idx)
                for shift in range(cross_deg):
                    v = (1, h, (u_idx + shift) % w)
                    assert color[u] != color[v]
                    add_edge(u, v)

            assert len(adj) == 2 * (1 + d + (h - 1) * w)
            for u, nbrs in adj.items():
                assert len(nbrs) == d
                for v in nbrs:
                    assert color[u] != color[v]

            used_edges = set()
            for idx in range(w):
                i = idx // (d - 1)
                e0 = frozenset({(0, 1, i), (0, 2, idx)})
                assert (0, 2, idx) in adj[(0, 1, i)]
                path_edges = [e0]
                for lvl in range(3, h + 1):
                    ek = frozenset({(0, lvl - 1, idx), (0, lvl, idx)})
                    assert (0, lvl, idx) in adj[(0, lvl - 1, idx)]
                    path_edges.append(ek)
                assert len(path_edges) == h - 1
                for ek in path_edges:
                    assert ek not in used_edges
                    used_edges.add(ek)
            checked += 1

    print(
        f"[PASS] Linear-width strip star transformers verified for {checked} "
        "(q, h) pairs (q=4..7, h=2,4,8)"
    )


if __name__ == "__main__":
    verify_f4_k53_suspension()
    verify_f2_grid_k53_suspension()
    verify_loose_triangle_absorbers()
    verify_k23_trades_and_absorbers()
    verify_linear_strip_transformers()
    print("ALL ABSORBER AND STRIP CHECKS PASSED")
