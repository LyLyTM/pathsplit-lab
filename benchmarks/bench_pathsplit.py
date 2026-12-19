"""Benchmark pathsplit-lab: 15 bang mo phong dinh ly chia doi duong dai nhat.

Chay: python3 benchmarks/bench_pathsplit.py
"""

import itertools
import random
import statistics as st
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from pathsplit_lab.core import *  # noqa: F401,F403
from pathsplit_lab.core import _objective  # noqa: F401

rng = random.Random(20261219)


def mean(xs):
    return st.mean(xs) if xs else float("nan")


def analyze(g):
    n = len(g)
    pn, dp = path_number_table(g)
    q = pn[(1 << n) - 1]
    opt, cnt, mask = optimal_partition(pn, n)
    return n, pn, dp, q, opt, cnt, mask


def val(pn, n, mask):
    return partition_value(pn, n, mask)


print("=== T1. Ho do thi co ten: q, ceil(q/2), opt, so phan hoach toi uu, heuristic ===")
families = [
    ("K10", complete_graph(10)), ("P12", path_graph(12)),
    ("C11", cycle_graph(11)), ("Petersen", petersen_graph()),
    ("grid3x5", grid_graph(3, 5)), ("ladder7", ladder_graph(7)),
    ("wheel12", wheel_graph(12)), ("K4,9", complete_bipartite(4, 9)),
    ("3xK5", disjoint_cliques([5, 5, 5])),
    ("2xK6+K4", disjoint_cliques([6, 6, 4])),
    ("windmill5xK4", windmill(5, 4)), ("book11", book_graph(11)),
    ("binary15", binary_tree(15)), ("circulant14(1,5)", circulant(14, [1, 5])),
    ("circulant13(1,4)", circulant(13, [1, 4])),
]
for name, g in families:
    n, pn, dp, q, opt, cnt, _ = analyze(g)
    print(f"{name:16s} n={n:2d} q={q:2d} ceil={ceil_half(q):2d} opt={opt} "
          f"cnt={cnt:6d} bfs={val(pn, n, best_bfs_parity(g, pn))} "
          f"warm={val(pn, n, warmup_partition(g, pn, dp))} "
          f"greedy={val(pn, n, greedy_insert(g, pn))} "
          f"ls={val(pn, n, local_search(g, pn, rng, restarts=6, seeds=[greedy_insert(g, pn)]))}")

print("\n=== T2. Exhaustive n=6 (32768 do thi): dinh ly, dang manh, (a,b) tong quat ===")
pairs = list(itertools.combinations(range(6), 2))
viol = strong_viol = gen_viol = tight = 0
opt_by_q = {}
tight_density, loose_density = [], []
bfs_gap, greedy_gap = [], []
for bits in range(1 << 15):
    edges = [pairs[i] for i in range(15) if (bits >> i) & 1]
    g = make_graph(6, edges)
    pn, _ = path_number_table(g)
    q = pn[63]
    opt, _, _ = optimal_partition(pn, 6)
    viol += opt > ceil_half(q)
    tight += opt == ceil_half(q)
    (tight_density if opt == ceil_half(q) else loose_density).append(len(edges) / 15)
    opt_by_q.setdefault(q, []).append(opt)
    for a in range(7):
        for b in range(a, 7):
            if a + b == q and feasible_ab(pn, 6, a, b) is None:
                gen_viol += 1
            if b <= a + 2 and a + b >= q and feasible_ab(pn, 6, a, b) is None:
                strong_viol += 1
    bfs_gap.append(val(pn, 6, best_bfs_parity(g, pn)) - opt)
    greedy_gap.append(val(pn, 6, greedy_insert(g, pn)) - opt)
print(f"vi pham dinh ly={viol} dang manh={strong_viol} (a,b) a+b=q={gen_viol} "
      f"chat opt=ceil: {tight}/32768 ({tight/32768:.1%})")
print(f"mat do TB do thi chat={mean(tight_density):.3f} khong chat={mean(loose_density):.3f}")
for q in sorted(opt_by_q):
    xs = opt_by_q[q]
    print(f"q={q}: {len(xs):6d} do thi, opt TB={mean(xs):.2f} max={max(xs)} ceil={ceil_half(q)}")
print(f"gap BFS parity TB={mean(bfs_gap):.3f} max={max(bfs_gap)}; "
      f"greedy TB={mean(greedy_gap):.3f} max={max(greedy_gap)}")

print("\n=== T3. G(12,p) theo mat do: ti so opt/ceil(q/2), chat, gap heuristic ===")
for p in (0.1, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8):
    qs, opts, ratios, tight_c = [], [], [], 0
    gaps = {"bfs": [], "greedy": [], "ls": []}
    for _ in range(50):
        g = random_gnp(12, p, rng)
        n, pn, dp, q, opt, cnt, _ = analyze(g)
        qs.append(q); opts.append(opt)
        ratios.append(opt / ceil_half(q) if q else 0)
        tight_c += opt == ceil_half(q)
        gaps["bfs"].append(val(pn, n, best_bfs_parity(g, pn)) - opt)
        gaps["greedy"].append(val(pn, n, greedy_insert(g, pn)) - opt)
        gaps["ls"].append(val(pn, n, local_search(
            g, pn, rng, restarts=6,
            seeds=[greedy_insert(g, pn), best_bfs_parity(g, pn)])) - opt)
    print(f"p={p:.2f} q~{mean(qs):5.2f} opt~{mean(opts):.2f} ratio~{mean(ratios):.2f} "
          f"tight {tight_c}/50 gap bfs {mean(gaps['bfs']):.2f}/{max(gaps['bfs'])} "
          f"greedy {mean(gaps['greedy']):.2f}/{max(gaps['greedy'])} "
          f"ls {mean(gaps['ls']):.2f}/{max(gaps['ls'])}")

print("\n=== T4. Che do khong tam thuong n >> q: ho thua/dac biet ===")
gens4 = [
    ("split4+10 p.5", lambda: split_graph(4, 10, 0.5, rng)),
    ("split6+8 p.3", lambda: split_graph(6, 8, 0.3, rng)),
    ("chordal14 p.15", lambda: random_chordal(14, 0.15, rng)),
    ("planted9+.05+6la", lambda: planted_path_chords(9, 0.05, rng, extra_leaves=6)),
    ("G(15,.12)", lambda: random_gnp(15, 0.12, rng)),
    ("cay15", lambda: random_tree(15, rng)),
]
for name, gen in gens4:
    qs, opts, bfss, greedys, tight_c = [], [], [], [], 0
    for _ in range(30):
        g = gen()
        n, pn, dp, q, opt, cnt, _ = analyze(g)
        qs.append(q); opts.append(opt); tight_c += opt == ceil_half(q)
        bfss.append(val(pn, n, best_bfs_parity(g, pn)))
        greedys.append(val(pn, n, greedy_insert(g, pn)))
    print(f"{name:18s} q~{mean(qs):5.2f} ceil~{mean([ceil_half(q) for q in qs]):.2f} "
          f"opt~{mean(opts):.2f} bfs~{mean(bfss):.2f} greedy~{mean(greedys):.2f} tight {tight_c}/30")

print("\n=== T5. Do bao phu cau truc chung minh (proof_search, a=b=ceil(q/2)) ===")
gens5 = [
    ("G(14,.2)", lambda: random_gnp(14, 0.2, rng)),
    ("split4+10", lambda: split_graph(4, 10, 0.5, rng)),
    ("chordal14 p.15", lambda: random_chordal(14, 0.15, rng)),
    ("planted9+6la", lambda: planted_path_chords(9, 0.05, rng, extra_leaves=6)),
    ("hop clique", lambda: disjoint_cliques([5, 5, 4])),
    ("windmill5xK4", lambda: windmill(5, 4)),
    ("cay15", lambda: random_tree(15, rng)),
]
for name, gen in gens5:
    methods = Counter()
    for _ in range(25):
        g = gen()
        n, pn, dp, q, opt, cnt, _ = analyze(g)
        a = ceil_half(q)
        mask, method = proof_search(g, a, a, rng)
        methods[method] += 1
    print(f"{name:16s} {dict(methods)}")

print("\n=== T6. (a,b) tong quat a+b=q (Path Partition Conjecture, instance nho) ===")
for name, gen in [("G(12,.35)", lambda: random_gnp(12, 0.35, rng)),
                  ("split5+8", lambda: split_graph(5, 8, 0.5, rng)),
                  ("planted9+5la", lambda: planted_path_chords(9, 0.08, rng, extra_leaves=5))]:
    infeasible = Counter()
    total = 0
    min_b_gap = []
    for _ in range(40):
        g = gen()
        n, pn, dp, q, opt, cnt, _ = analyze(g)
        for a in range(1, q):
            b = q - a
            total += 1
            if feasible_ab(pn, n, a, b) is None:
                infeasible[(a, b)] += 1
            # b nho nhat kha thi cho a nay so voi q-a
            bb = next((x for x in range(n + 1)
                       if feasible_ab(pn, n, a, x) is not None), None)
            if bb is not None:
                min_b_gap.append(bb - (q - a))
    print(f"{name:16s} cap (a,b) a+b=q: {total}, khong kha thi: {sum(infeasible.values())} "
          f"{dict(infeasible)}; min_b-(q-a) TB={mean(min_b_gap):.2f} min={min(min_b_gap)}")

print("\n=== T7. Warm-up moc ceil(2q/3) vs dinh ly ceil(q/2) ===")
for name, gen in [("G(12,.3)", lambda: random_gnp(12, 0.3, rng)),
                  ("G(12,.6)", lambda: random_gnp(12, 0.6, rng)),
                  ("split5+8", lambda: split_graph(5, 8, 0.5, rng)),
                  ("planted10+4la", lambda: planted_path_chords(10, 0.08, rng, extra_leaves=4))]:
    warm, bound23, ceilq, opts, viol = [], [], [], [], 0
    for _ in range(40):
        g = gen()
        n, pn, dp, q, opt, cnt, _ = analyze(g)
        w = val(pn, n, warmup_partition(g, pn, dp))
        warm.append(w); bound23.append(-(-2 * q // 3))
        ceilq.append(ceil_half(q)); opts.append(opt)
        viol += w > -(-2 * q // 3)
    print(f"{name:16s} warm~{mean(warm):.2f} ceil(2q/3)~{mean(bound23):.2f} "
          f"ceil(q/2)~{mean(ceilq):.2f} opt~{mean(opts):.2f} vi pham warm-up={viol}")

print("\n=== T8. Folklore min(a,b)<=2: pn(B) so voi q-a ===")
for name, gen in [("G(12,.4)", lambda: random_gnp(12, 0.4, rng)),
                  ("split5+8", lambda: split_graph(5, 8, 0.5, rng))]:
    for a in (1, 2):
        slack, viol = [], 0
        for _ in range(40):
            g = gen()
            n, pn, dp, q, opt, cnt, _ = analyze(g)
            mask, _ = folklore_partition(g, a, rng)
            pb = pn[(1 << n) - 1 ^ mask]
            slack.append((q - a) - pb)
            viol += pb > q - a or pn[mask] > a
        print(f"{name:12s} a={a}: slack (q-a)-pn(B) TB={mean(slack):.2f} "
              f"min={min(slack)} vi pham={viol}")

print("\n=== T9. Cau truc chu trinh: ton tai chu trinh do b / b-2, gia tri phan hoach ===")
for name, gen in [("G(13,.25)", lambda: random_gnp(13, 0.25, rng)),
                  ("planted10+4la", lambda: planted_path_chords(10, 0.08, rng, extra_leaves=4)),
                  ("split5+8", lambda: split_graph(5, 8, 0.5, rng))]:
    has_b = has_bm2 = 0
    cyc_vals, layer_vals = [], []
    trials = 30
    for _ in range(trials):
        g = gen()
        n, pn, dp, q, opt, cnt, _ = analyze(g)
        a = b = ceil_half(q)
        cycles_b = find_cycles(g, b, limit=50)
        has_b += bool(cycles_b)
        if cycles_b:
            vals = []
            for cyc in cycles_b:
                r = cycle_partition(g, cyc, b, pn)
                if r:
                    vals.append(r[1])
            if vals:
                cyc_vals.append(min(vals) - a)
        if b >= 5:
            cycles_bm2 = find_cycles(g, b - 2, limit=20)
            has_bm2 += bool(cycles_bm2)
            for cyc in cycles_bm2[:5]:
                cmask = 0
                for v in cyc:
                    cmask |= 1 << v
                layer_vals.append(
                    val(pn, n, layer_parity_partition(g, cmask)) - a)
    print(f"{name:16s} co chu trinh b: {has_b}/{trials}, b-2: {has_bm2}/{trials}; "
          f"cycle_partition-a TB={mean(cyc_vals):.2f} max={max(cyc_vals) if cyc_vals else '-'}; "
          f"lop b-2 -a TB={mean(layer_vals):.2f} max={max(layer_vals) if layer_vals else '-'}")

print("\n=== T10. Heuristic tren ho kho: gap so voi opt va ti le cham opt ===")
gens10 = [
    ("G(12,.5)", lambda: random_gnp(12, 0.5, rng)),
    ("G(13,.35)", lambda: random_gnp(13, 0.35, rng)),
    ("split6+7", lambda: split_graph(6, 7, 0.5, rng)),
    ("hop clique", lambda: disjoint_cliques([6, 5, 4])),
    ("chordal13 p.3", lambda: random_chordal(13, 0.3, rng)),
]
methods10 = ["bfs", "greedy", "alt-bfs", "random200", "sa", "ls"]
for name, gen in gens10:
    gaps = {m: [] for m in methods10}
    for _ in range(30):
        g = gen()
        n, pn, dp, q, opt, cnt, _ = analyze(g)
        masks = {
            "bfs": best_bfs_parity(g, pn),
            "greedy": greedy_insert(g, pn),
            "alt-bfs": alternating_partition(g, bfs_order(g)),
            "random200": random_best(g, pn, rng, tries=200),
            "sa": simulated_annealing(g, pn, rng, steps=3000),
            "ls": local_search(g, pn, rng, restarts=8,
                               seeds=[greedy_insert(g, pn),
                                      best_bfs_parity(g, pn)]),
        }
        for m in methods10:
            gaps[m].append(val(pn, n, masks[m]) - opt)
    line = " ".join(
        f"{m} {mean(gaps[m]):.2f}/{max(gaps[m])}/"
        f"{sum(x == 0 for x in gaps[m])}/30" for m in methods10)
    print(f"{name:16s} {line}")

print("\n=== T11. Hill-climbing doi khang: do thi thua nhat van chat, BFS parity te nhat ===")
for n, min_q in ((12, 8), (14, 9)):
    g, best, _ = hill_climb_adversarial(random_gnp(n, 0.4, rng), rng,
                                        steps=400, objective="tightness",
                                        min_q=min_q)
    nn, pn, dp, q, opt, cnt, _ = analyze(g)
    m = sum(a.bit_count() for a in g) // 2
    print(f"tight n={n} q>={min_q}: q={q} opt={opt} ceil={ceil_half(q)} "
          f"m={m} mat do={m/(n*(n-1)/2):.3f}")
for n in (12, 14):
    g, best, _ = hill_climb_adversarial(random_gnp(n, 0.35, rng), rng,
                                        steps=400, objective="bfs_gap")
    nn, pn, dp, q, opt, cnt, _ = analyze(g)
    print(f"bfs_gap n={n}: q={q} opt={opt} bfs={val(pn, n, best_bfs_parity(g, pn))} "
          f"gap={best[0]}")

print("\n=== T12. So phan hoach toi uu va mat can bang kich thuoc ===")
for name, gen in [("G(12,.3)", lambda: random_gnp(12, 0.3, rng)),
                  ("G(12,.6)", lambda: random_gnp(12, 0.6, rng)),
                  ("split5+8", lambda: split_graph(5, 8, 0.5, rng))]:
    fracs, imbal = [], []
    for _ in range(40):
        g = gen()
        n, pn, dp, q, opt, cnt, mask = analyze(g)
        fracs.append(cnt / 2 ** n)
        # mat can bang nho nhat trong cac phan hoach toi uu
        full = (1 << n) - 1
        best_imb = min(abs(m.bit_count() - (n - m.bit_count()))
                       for m in range(full + 1)
                       if max(pn[m], pn[full ^ m]) == opt)
        imbal.append(best_imb)
    print(f"{name:12s} ti le mask toi uu TB={mean(fracs):.4f} "
          f"lech kich thuoc nho nhat TB={mean(imbal):.2f} max={max(imbal)}")

print("\n=== T13. Dang manh lech can bang (a,b)=(t-1,t+1) voi a+b=q hoac q+1 ===")
for name, gen in [("G(13,.3)", lambda: random_gnp(13, 0.3, rng)),
                  ("planted10+4la", lambda: planted_path_chords(10, 0.08, rng, extra_leaves=4)),
                  ("split5+9", lambda: split_graph(5, 9, 0.5, rng))]:
    res = Counter()
    for _ in range(30):
        g = gen()
        n, pn, dp, q, opt, cnt, _ = analyze(g)
        for da, db in ((0, 0), (-1, 1), (-1, 2), (0, 2)):
            a = ceil_half(q) + da
            b = ceil_half(q) + db
            if a < 0:
                continue
            feas = feasible_ab(pn, n, a, b) is not None
            mask, method = proof_search(g, a, b, rng)
            res[(da, db, feas, mask is not None)] += 1
    print(name, {k: v for k, v in sorted(res.items())})

print("\n=== T14. pn theo thanh phan: hop cua cac clique/cay tron ===")
for sizes in ([4, 4, 4, 4], [7, 3, 3], [8, 8], [5, 5, 5]):
    g = disjoint_cliques(sizes)
    n, pn, dp, q, opt, cnt, _ = analyze(g)
    print(f"cliques {sizes}: n={n} q={q} opt={opt} ceil={ceil_half(q)} cnt={cnt}")
for _ in range(3):
    g = make_graph(14, edges_of(disjoint_cliques([6, 4]))
                   + [(e[0] + 10, e[1] + 10) for e in edges_of(path_graph(4))])
    n, pn, dp, q, opt, cnt, _ = analyze(g)
    print(f"K6+K4+P4: n={n} q={q} opt={opt} ceil={ceil_half(q)} cnt={cnt}")

print("\n=== T15. Thoi gian oracle pn table theo n (G(n,.4), TB 5 lan) ===")
for n in (8, 10, 12, 14, 15):
    times = []
    for _ in range(5):
        g = random_gnp(n, 0.4, rng)
        t0 = time.time()
        pn, _ = path_number_table(g)
        optimal_partition(pn, n)
        times.append(time.time() - t0)
    print(f"n={n}: {mean(times)*1000:.1f} ms")
