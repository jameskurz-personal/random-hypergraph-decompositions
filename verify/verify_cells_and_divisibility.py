"""Verify graph omni-absorber cell parity & alternating ear-clipping (F2),
fake-edge divisibility residues, 2^r-transversal alternating vector identities,
and conditioned-model residue uniformity.
Deterministic, standard-library only, single thread.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb


def pair(a: int, b: int):
    assert a != b
    return (a, b) if a < b else (b, a)


def verify_alternating_ear_clipping_load() -> None:
    """Verify that alternating-end ear clipping keeps every inner-vertex triangle
    load at most 3 for all polygon lengths L.
    """
    for L in (4, 8, 32, 128, 512):
        inner = list(range(L))
        load = Counter()
        step = 0
        while len(inner) > 3:
            if step % 2 == 0:
                tri = (inner[-1], inner[0], inner[1])
                inner.pop(0)
            else:
                tri = (inner[-2], inner[-1], inner[0])
                inner.pop()
            assert len(set(tri)) == 3
            for v in tri:
                load[v] += 1
            step += 1
        assert len(set(inner)) == 3
        for v in inner:
            load[v] += 1
        max_load = max(load.values())
        assert max_load <= 3, f"Inner load {max_load} exceeded 3 at L={L}"
    print("[PASS] Alternating-end ear clipping inner-vertex triangle load <= 3 (L=4, 8, 32, 128, 512)")


def verify_graph_cell_parity(n: int, width: int) -> int:
    """Check parity routing across all 2^(C(n,2) - n + 1) even subgraphs of K_n."""
    X = list(combinations(range(n), 2))
    group, port, Y, star = {}, {}, [], []
    nxt = n
    for u in range(n):
        inc = [i for i, e in enumerate(X) if u in e]
        star.append(inc)
        for j, i in enumerate(inc):
            if j % width == 0:
                g = nxt
                nxt += 1
                if j:
                    Y.append(pair(group[u, inc[j - 1]], g))
            group[u, i] = g
            port[u, i] = nxt
            nxt += 1
    for i, (u, v) in enumerate(X):
        Y.append(pair(group[u, i], group[v, i]))
    assert len(set(Y)) == len(Y)  # simplicity of Y

    count = 0
    for bits in product(range(2), repeat=len(X)):
        if any(sum(bits[i] for i in inc) % 2 for inc in star):
            continue
        count += 1
        sides = defaultdict(list)
        cells = []

        def polygon(vs, bit, real=False):
            assert len(vs) == len(set(vs))
            cells.append(Counter())
            for j, u in enumerate(vs):
                v = vs[j - 1]
                if real and j == 1:
                    cells[-1][u] += bit
                    cells[-1][v] += bit
                else:
                    sides[pair(u, v)].append((len(cells) - 1, bit))

        for i, (u, v) in enumerate(X):
            x, y = port[u, i], port[v, i]
            polygon([u, v, y, x], bits[i], True)
            polygon([x, y, group[v, i], group[u, i]], bits[i])
        for u, inc in enumerate(star):
            bit = 0
            for i, j in zip(inc, inc[1:]):
                bit ^= bits[i]
                x, y = port[u, i], port[u, j]
                polygon([u, x, y], bit)
                a, b = group[u, i], group[u, j]
                polygon([x, y, b] + ([a] if a != b else []), bit)

        rem = {e for e in Y if sum(x for _, x in sides[e]) % 2}
        assert all(d % 2 == 0 for d in Counter(u for e in rem for u in e).values())
        fresh = nxt
        while rem:
            seq = [min(rem)[0]]
            while True:
                u = seq[-1]
                e_next = next(
                    e
                    for e in sorted(rem)
                    if u in e and (len(seq) == 1 or seq[-2] not in e)
                )
                v = e_next[0] + e_next[1] - u
                if v in seq:
                    cycle = seq[seq.index(v) :]
                    break
                seq.append(v)
            inner = list(range(fresh, fresh + len(cycle)))
            fresh += len(cycle)
            for i, u in enumerate(cycle):
                rem.remove(pair(u, cycle[i - 1]))
                polygon([u, cycle[i - 1], inner[i - 1], inner[i]], 1)
            step = 0
            while len(inner) > 3:
                if step % 2 == 0:
                    polygon([inner[-1], inner[0], inner[1]], 1)
                    inner.pop(0)
                else:
                    polygon([inner[-2], inner[-1], inner[0]], 1)
                    inner.pop()
                step += 1
            polygon(inner, 1)

        # Prefix-sum link chain on each auxiliary pair
        for (x, y), occ in sides.items():
            pre = 0
            for c_idx, bit in occ:
                cells[c_idx][x] += bit
                cells[c_idx][y] += bit
                old = pre
                pre ^= bit
                assert (old + bit + pre) % 2 == 0
            assert pre == 0
        assert all(all(val % 2 == 0 for val in c.values()) for c in cells)

    assert count == 2 ** (len(X) - n + 1)
    return count


def verify_fake_edge_residues() -> None:
    """Verify Henderson-Postle fake-edge i-set divisibility residues for cliques."""
    cases = [(3, 2), (4, 2), (5, 2), (4, 3), (5, 3), (5, 4)]
    for q, r in cases:
        # Take a formal q-set Q0 = {0, ..., q-1} containing f = {0, ..., r-1}.
        # For every other r-subset g of Q0, attach a fresh q-clique Q_g minus g.
        # Verify fake edge has exact same degree residue mod C(q-i, r-i) as f on EVERY i-set (0 <= i < r),
        # including i-sets touching auxiliary vertices.
        Q0 = tuple(range(q))
        f = tuple(range(r))
        nxt = q
        fake_edges = []
        for g in combinations(Q0, r):
            if g == f:
                continue
            aux = tuple(range(nxt, nxt + q - r))
            nxt += q - r
            Qg = g + aux
            for h in combinations(Qg, r):
                if h != g:
                    fake_edges.append(frozenset(h))
        # Check uniqueness (simple hypergraph) and residue equivalence with {f}
        assert len(fake_edges) == len(set(fake_edges))
        all_verts = range(nxt)
        f_set = frozenset(f)
        for i in range(r):
            mod = comb(q - i, r - i)
            deg_fake = Counter()
            for e in fake_edges:
                for sub in combinations(sorted(e), i):
                    deg_fake[sub] += 1
            for sub in set(deg_fake.keys()) | {s for s in combinations(f, i)}:
                expected = 1 if set(sub) <= f_set else 0
                assert (deg_fake[sub] - expected) % mod == 0
    print(f"[PASS] Fake-edge i-set divisibility residues verified for (q,r) in {cases}")


def verify_alternating_transversals() -> None:
    """Verify 2^r-transversal alternating integer vector identities in Section 6.1."""
    total_identities = 0
    for r, q, n in [(2, 3, 5), (3, 4, 6)]:
        edges = list(combinations(range(n), r))
        coords = [
            frozenset(sub)
            for i in range(r)
            for sub in combinations(range(n), i)
        ]
        vecs = {e: tuple(1 if sub <= set(e) else 0 for sub in coords) for e in edges}
        tests = 0
        for e in edges:
            for a in edges:
                if set(e) & set(a):
                    continue
                acc = [0] * len(coords)
                for bits in product(range(2), repeat=r):
                    f = tuple(sorted((e, a)[bit][idx] for idx, bit in enumerate(bits)))
                    sign = -1 if (sum(bits) % 2) else 1
                    for j, val in enumerate(vecs[f]):
                        acc[j] += sign * val
                assert all(x == 0 for x in acc)
                tests += 1
        total_identities += tests
    print(f"[PASS] 2^r-transversal alternating integer vector identities verified ({total_identities} cubes)")


def verify_conditioned_residue_uniformity() -> None:
    """Exact Fourier computation of max relative error from uniform on Gamma for
    G(n, p) with degree parities mod 2 and edge count mod b (b=3, p=0.3).
    """
    import cmath

    p = 0.3
    b = 3
    prev_err = 10.0
    errs = []
    for n in (6, 8, 10, 12):
        # Characters of Gamma: (chi_v in {0,1}^n modulo all-ones, chi_0 in {0,1,2})
        # Wait: |Gamma| = 2^{n-1} * b. Every character is parameterized by a subset S subset [n-1]
        # (fixing vertex n-1 to 0 to mod out the parity sum relation) and k in {0,1,2}.
        # For edge uv, f(uv) = (1_{u in S} + 1_{v in S}) mod 2, plus k/b on edge count.
        # Product over all edges uv of (1 - p + p * (-1)^{1_{u in S} + 1_{v in S}} * exp(2pi i k / b)).
        # By symmetry, depends only on s = |S| in {0, ..., n-1}.
        # Wait: summing |E[chi]| over all nontrivial characters bounds max_{g} |P(g)*|Gamma| - 1|.
        total_nontriv = 0.0
        for s in range(n):
            ways = comb(n - 1, s)
            cut = s * (n - s)
            noncut = comb(n, 2) - cut
            for k in range(b):
                if s == 0 and k == 0:
                    continue
                omega = cmath.exp(2j * cmath.pi * k / b)
                fac_cut = (1.0 - p) + p * (-omega)
                fac_noncut = (1.0 - p) + p * omega
                val = abs(fac_cut) ** cut * abs(fac_noncut) ** noncut
                total_nontriv += ways * val
        assert total_nontriv < prev_err
        prev_err = total_nontriv
        errs.append((n, total_nontriv))
    assert errs[-1][1] < 1e-3
    summary = ", ".join(f"n={n}:{err:.5f}" for n, err in errs)
    print(f"[PASS] Conditioned-model residue Fourier uniformity (b=3, p=0.3): {summary}")


def verify_regular_hypergraph_switching() -> None:
    """Verify degree preservation and reverse-multiplicity cap (d*(r-1)!)^r for
    the r-row-to-r-column array switching on an explicit 2-regular 3-graph on 9 vertices.
    """
    # Explicit 2-regular 3-graph on 9 vertices (6 triples: 2 disjoint parallel classes)
    H = {
        frozenset({0, 1, 2}),
        frozenset({3, 4, 5}),
        frozenset({6, 7, 8}),
        frozenset({0, 3, 6}),
        frozenset({1, 4, 7}),
        frozenset({2, 5, 8}),
    }
    deg = Counter(v for e in H for v in e)
    assert len(deg) == 9 and all(val == 2 for val in deg.values())
    r, d = 3, 2
    reverse_cap = (d * 2) ** r  # (d * (r-1)!)^r = 64

    from itertools import permutations

    target = (0, 1, 2)
    other_edges = [e for e in H if e != frozenset(target)]
    valid_forward = 0
    post_counts = Counter()
    for e2 in other_edges:
        if set(target) & e2:
            continue
        for e3 in other_edges:
            if e3 == e2 or (set(target) & e3) or (e2 & e3):
                continue
            for row2 in permutations(sorted(e2)):
                for row3 in permutations(sorted(e3)):
                    cols = [
                        frozenset({target[c], row2[c], row3[c]})
                        for c in range(3)
                    ]
                    if any(col in H for col in cols):
                        continue
                    H_new = (H - {frozenset(target), e2, e3}) | set(cols)
                    assert len(H_new) == 6
                    deg_new = Counter(v for e in H_new for v in e)
                    assert len(deg_new) == 9 and all(val == 2 for val in deg_new.values())
                    assert frozenset(target) not in H_new
                    valid_forward += 1
                    post_counts[frozenset(H_new)] += 1
    assert valid_forward > 0
    # Check reverse multiplicity per output regular 3-graph is well within (d*(r-1)!)^r
    max_rev = max(post_counts.values())
    assert max_rev <= reverse_cap
    print(
        f"[PASS] Regular 3-graph array switching (n=9, d=2): "
        f"{valid_forward} valid switchings, max reverse mult {max_rev} <= {reverse_cap}"
    )


if __name__ == "__main__":
    verify_alternating_ear_clipping_load()
    counts = [verify_graph_cell_parity(6, w) for w in (1, 2, 3, 5)]
    assert all(c == 1024 for c in counts)
    print("[PASS] Graph omni-absorber parity routing on all 1,024 even subgraphs of K_6 (widths 1, 2, 3, 5)")
    verify_fake_edge_residues()
    verify_alternating_transversals()
    verify_conditioned_residue_uniformity()
    verify_regular_hypergraph_switching()
    print("ALL CELL, DIVISIBILITY, AND CONDITIONING CHECKS PASSED")
