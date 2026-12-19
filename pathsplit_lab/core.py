"""Mo phong dinh ly chia doi duong dai nhat (Hodor-Milanic, arXiv:2612.24047).

Path number pn(G) la so dinh toi da cua mot duong di trong G. Dinh ly:
moi do thi co pn(G) = q deu co phan hoach dinh thanh hai phan, moi phan
cam sinh do thi con co path number toi da ceil(q/2). Ban manh hon:
voi a <= b <= a+2 va pn(G) <= a+b, G co (a,b)-phan hoach (pn phan mot
<= a, pn phan hai <= b) -- truong hop can bang cua Path Partition
Conjecture (Lovasz-Mihok 1981), cai thien moc cu ceil(3q/5).

Module nay cai dat:
- oracle chinh xac pn cho moi tap con bang DP Held-Karp (bitmask),
- oracle phan hoach toi uu (min max pn hai phan) + dem so phan hoach,
- kiem tra (a,b)-phan hoach tong quat,
- cac cau truc trong chung minh: phan hoach theo parity lop BFS,
  chu trinh do b / >= b voi <= b dinh dinh kem (Observation cua
  Dunbar-Frick), chu trinh b-2 + lop, folklore min(a,b) <= 2,
  warm-up duong 2q/3 cho moc ceil(2q/3),
- heuristic: greedy chen dinh, local search lat dinh/hoan doi,
  simulated annealing, phan hoach ngau nhien, xen ke theo thu tu,
- cac ho do thi: day du, duong, chu trinh, cay, luoi, Petersen,
  hypercube, hai phia day du, windmill, book, hop clique roi,
  circulant, G(n,p), cay ngau nhien, duong trong + day cung,
  split graph, chordal ngau nhien,
- hill-climbing doi khang tren tap canh de san instance kho.

Do thi bieu dien bang tuple bitmask ke: adj[v] co bit u neu co canh v-u.
"""

import itertools
import math
import random
from collections import deque


# ---------------------------------------------------------------- do thi co ban

def make_graph(n, edges):
    adj = [0] * n
    for u, v in edges:
        if u == v:
            continue
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return tuple(adj)


def edges_of(adj):
    n = len(adj)
    return [(u, v) for u in range(n) for v in range(u + 1, n)
            if (adj[u] >> v) & 1]


def degrees(adj):
    return [a.bit_count() for a in adj]


def components(adj, mask=None):
    n = len(adj)
    if mask is None:
        mask = (1 << n) - 1
    seen = 0
    comps = []
    rest = mask
    while rest:
        lsb = rest & -rest
        s = lsb.bit_length() - 1
        comp = 0
        stack = [s]
        seen |= lsb
        while stack:
            v = stack.pop()
            comp |= 1 << v
            nxt = adj[v] & mask & ~seen
            while nxt:
                b = nxt & -nxt
                seen |= b
                stack.append(b.bit_length() - 1)
                nxt ^= b
        comps.append(comp)
        rest = mask & ~seen
    return comps


def bfs_distances(adj, seeds):
    """Khoang cach tu tap seed (bitmask hoac iterable); -1 neu khong toi."""
    n = len(adj)
    if isinstance(seeds, int):
        seed_list = [v for v in range(n) if (seeds >> v) & 1]
    else:
        seed_list = list(seeds)
    dist = [-1] * n
    dq = deque()
    for s in seed_list:
        if dist[s] < 0:
            dist[s] = 0
            dq.append(s)
    while dq:
        v = dq.popleft()
        nxt = adj[v]
        while nxt:
            b = nxt & -nxt
            u = b.bit_length() - 1
            nxt ^= b
            if dist[u] < 0:
                dist[u] = dist[v] + 1
                dq.append(u)
    return dist


# ---------------------------------------------------------------- oracle pn

def path_number_table(adj):
    """pn[mask] = path number cua do thi cam sinh tren mask, moi mask.

    DP Held-Karp: dp[mask] = bitmask cac dinh cuoi cua duong Hamilton
    cua mask. Sau do pn[mask] = max popcount cua submask co duong
    Hamilton, tinh bang SOS DP.
    """
    n = len(adj)
    N = 1 << n
    dp = [0] * N
    for v in range(n):
        dp[1 << v] = 1 << v
    for mask in range(N):
        ends = dp[mask]
        if not ends:
            continue
        e = ends
        while e:
            b = e & -e
            v = b.bit_length() - 1
            e ^= b
            nxt = adj[v] & ~mask
            while nxt:
                b2 = nxt & -nxt
                dp[mask | b2] |= b2
                nxt ^= b2
    pn = [mask.bit_count() if dp[mask] else 0 for mask in range(N)]
    for v in range(n):
        bit = 1 << v
        for mask in range(N):
            if mask & bit and pn[mask ^ bit] > pn[mask]:
                pn[mask] = pn[mask ^ bit]
    return pn, dp


def path_number(adj):
    pn, _ = path_number_table(adj)
    return pn[(1 << len(adj)) - 1]


def longest_path(adj, dp=None, order=None):
    """Mot duong di co `order` dinh (mac dinh: duong dai nhat), dang list."""
    n = len(adj)
    if dp is None:
        _, dp = path_number_table(adj)
    best_mask, best_size = 0, -1
    for mask in range(1 << n):
        if dp[mask] and (order is None or mask.bit_count() == order):
            if mask.bit_count() > best_size:
                best_mask, best_size = mask, mask.bit_count()
    if best_mask == 0:
        return []
    # dung lai: chon dinh cuoi, lui dan theo dp
    path = []
    mask = best_mask
    end = (dp[mask] & -dp[mask]).bit_length() - 1
    while mask:
        path.append(end)
        prev = mask ^ (1 << end)
        if not prev:
            break
        cand = adj[end] & prev & dp[prev]
        end = (cand & -cand).bit_length() - 1
        mask = prev
    path.reverse()
    return path


def partition_value(pn, n, mask):
    full = (1 << n) - 1
    return max(pn[mask], pn[full ^ mask])


def optimal_partition(pn, n):
    """(gia tri toi uu, so mask dat toi uu, mot mask toi uu).

    Mask va phan bu dem rieng (phan hoach co thu tu).
    """
    full = (1 << n) - 1
    best, count, best_mask = None, 0, 0
    for mask in range(full + 1):
        val = max(pn[mask], pn[full ^ mask])
        if best is None or val < best:
            best, count, best_mask = val, 1, mask
        elif val == best:
            count += 1
    return best, count, best_mask


def feasible_ab(pn, n, a, b):
    """Co (a,b)-phan hoach khong? Tra mask phan mot hoac None."""
    full = (1 << n) - 1
    for mask in range(full + 1):
        if pn[mask] <= a and pn[full ^ mask] <= b:
            return mask
    return None


def ceil_half(q):
    return -(-q // 2)


# ---------------------------------------------------------------- chu trinh

def find_cycles(adj, order, limit=None):
    """Liet ke chu trinh don co dung `order` dinh, dang tuple thu tu vong.

    Chuan hoa: dinh nho nhat dung dau, huong sao cho phan tu thu hai
    nho hon phan tu cuoi.
    """
    n = len(adj)
    out = []
    if order < 3 or order > n:
        return out
    for s in range(n):
        # duong bat dau tai s, moi dinh khac > s (s la nho nhat cua chu trinh)
        stack = [(s, 1 << s, [s])]
        while stack:
            v, mask, path = stack.pop()
            if len(path) == order:
                if (adj[v] >> s) & 1 and path[1] < path[-1]:
                    out.append(tuple(path))
                    if limit is not None and len(out) >= limit:
                        return out
                continue
            nxt = adj[v] & ~mask
            while nxt:
                b = nxt & -nxt
                u = b.bit_length() - 1
                nxt ^= b
                if u > s:
                    stack.append((u, mask | b, path + [u]))
    return out


def cycle_attachments(adj, cycle):
    cset = set(cycle)
    return [v for v in cycle
            if any(u not in cset for u in range(len(adj))
                   if (adj[v] >> u) & 1)]


def has_cycle_order(adj, order):
    return len(find_cycles(adj, order, limit=1)) > 0


# ---------------------------------------------------------------- cau truc chung minh

def layer_parity_partition(adj, seeds):
    """Phan hoach theo parity khoang cach tu tap seed.

    Dinh khong toi duoc (thanh phan khac) duoc BFS parity rieng tu
    dinh nho nhat cua thanh phan. Tra mask phan chan (dist chan).
    """
    n = len(adj)
    dist = bfs_distances(adj, seeds)
    mask = 0
    for v in range(n):
        if dist[v] >= 0 and dist[v] % 2 == 0:
            mask |= 1 << v
    rest = [v for v in range(n) if dist[v] < 0]
    if rest:
        # xu ly tung thanh phan con lai rieng
        seen = set()
        for s in rest:
            if s in seen:
                continue
            d = bfs_distances(adj, [s])
            for v in rest:
                if d[v] >= 0:
                    seen.add(v)
                    if d[v] % 2 == 0:
                        mask |= 1 << v
    return mask


def cycle_partition(adj, cycle, b, pn=None):
    """Cau truc Observation Dunbar-Frick: chu trinh c >= b, <= b dinh
    dinh kem. Chon U (size b, chua moi dinh dinh kem) sao cho phan
    hoach tot nhat; A = (C\\U) + lop le, B = U + lop chan.

    Tra (mask_A, gia tri max pn) hoac None neu khong ap dung duoc.
    """
    n = len(adj)
    c = len(cycle)
    att = cycle_attachments(adj, cycle)
    if c < b or len(att) > b:
        return None
    if pn is None:
        pn, _ = path_number_table(adj)
    cmask = 0
    for v in cycle:
        cmask |= 1 << v
    dist = bfs_distances(adj, cmask)
    odd_layers = 0
    even_layers = 0
    for v in range(n):
        if dist[v] > 0:
            if dist[v] % 2 == 1:
                odd_layers |= 1 << v
            else:
                even_layers |= 1 << v
    others = [v for v in cycle if v not in att]
    need = b - len(att)
    best = None
    combos = itertools.combinations(others, need) if need <= len(others) else []
    for extra in combos:
        U = set(att) | set(extra)
        umask = 0
        for v in U:
            umask |= 1 << v
        mask_a = (cmask & ~umask) | odd_layers
        val = partition_value(pn, n, mask_a)
        # kiem tra dung (a,b) theo huong: pn(A) co the > a neu cau truc
        # khong dat; gia tri tra ve de nguoi goi tu danh gia
        if best is None or val < best[1]:
            best = (mask_a, val)
    return best


def folklore_partition(adj, a, rng=None, tries=40):
    """min(a,b) <= 2: a=1 tap doc lap cuc dai, a=2 matching cam sinh
    cuc dai. Thu nhieu thu tu, tra mask A tot nhat (pn(A) <= a)."""
    n = len(adj)
    rng = rng or random.Random(0)
    best = None
    pn, _ = path_number_table(adj)
    for t in range(tries):
        order = list(range(n))
        if t:
            rng.shuffle(order)
        if a == 1:
            A = 0
            blocked = 0
            for v in order:
                if not (blocked >> v) & 1:
                    A |= 1 << v
                    blocked |= adj[v] | (1 << v)
            mask = A
        elif a == 2:
            used = 0
            matched = 0
            for u, v in [(x, y) for x in order for y in order if x < y]:
                if (adj[u] >> v) & 1 and not (used >> u) & 1 \
                        and not (used >> v) & 1:
                    # induced: khong canh nao giua {u,v} va matched
                    if adj[u] & matched == 0 and adj[v] & matched == 0:
                        matched |= (1 << u) | (1 << v)
                        used |= (1 << u) | (1 << v)
            mask = matched
            for v in range(n):
                if not (used >> v) & 1 and adj[v] & matched == 0:
                    mask |= 1 << v
        else:
            return None
        val = partition_value(pn, n, mask)
        if best is None or val < best[1]:
            best = (mask, val)
    return best


def proof_search(adj, a, b, rng=None, cycle_limit=400):
    """Thu cac cau truc trong chung minh de tim (a,b)-phan hoach.

    Tra (mask, ten_phuong_phap) hoac (None, None). Day la ban tim kiem
    tren moi lua chon (moi goc BFS, moi chu trinh), manh hon chung minh
    goc mot chut -- dung de do do bao phu cua cac cau truc.
    """
    n = len(adj)
    rng = rng or random.Random(0)
    # chung minh gia su lien thong: xu ly tung thanh phan roi hop lai
    # (pn cua hop = max pn cac thanh phan)
    comps = components(adj)
    if len(comps) > 1:
        mask = 0
        methods = []
        for comp in comps:
            verts = [v for v in range(n) if (comp >> v) & 1]
            index = {v: i for i, v in enumerate(verts)}
            sub = make_graph(len(verts),
                             [(index[u], index[v]) for u, v in edges_of(adj)
                              if u in index and v in index])
            sub_mask, method = proof_search(sub, a, b, rng, cycle_limit)
            if sub_mask is None:
                return None, None
            methods.append(method)
            for i, v in enumerate(verts):
                if (sub_mask >> i) & 1:
                    mask |= 1 << v
        return mask, "components:" + "+".join(sorted(set(methods)))
    pn, dp = path_number_table(adj)
    full = (1 << n) - 1

    def ok(mask):
        return pn[mask] <= a and pn[full ^ mask] <= b

    # tam thuong theo kich thuoc: |A| <= a, |B| <= b
    if n <= a + b:
        for size in range(max(0, n - b), min(a, n) + 1):
            mask = (1 << size) - 1
            if ok(mask):
                return mask, "size-trivial"
    # folklore min <= 2 (ca hai huong)
    if a <= 2:
        r = folklore_partition(adj, a, rng)
        if r and ok(r[0]):
            return r[0], "folklore-a"
    if b <= 2:
        r = folklore_partition(adj, b, rng)
        if r and ok(full ^ r[0]):
            return full ^ r[0], "folklore-b"
    # chu trinh do b, hoac >= b voi <= b dinh dinh kem
    for c in range(b, n + 1):
        for cyc in find_cycles(adj, c, limit=cycle_limit):
            if len(cycle_attachments(adj, cyc)) <= b:
                r = cycle_partition(adj, cyc, b, pn)
                if r and ok(r[0]):
                    return r[0], "cycle>=b"
    # chu trinh b-2 + parity lop
    if b >= 5:
        for cyc in find_cycles(adj, b - 2, limit=cycle_limit):
            cmask = 0
            for v in cyc:
                cmask |= 1 << v
            for seed_mask in (cmask,):
                mask = layer_parity_partition(adj, seed_mask)
                if ok(mask):
                    return mask, "cycle-b-2-layers"
                if ok(full ^ mask):
                    return full ^ mask, "cycle-b-2-layers-flip"
    # parity lop BFS tu moi goc (ca seed la duong dai nhat)
    for s in range(n):
        mask = layer_parity_partition(adj, [s])
        if ok(mask):
            return mask, "bfs-parity"
        if ok(full ^ mask):
            return full ^ mask, "bfs-parity-flip"
    return None, None


def warmup_partition(adj, pn=None, dp=None):
    """Warm-up moc ceil(2q/3): parity khoang cach tu duong 2q/3 dinh."""
    n = len(adj)
    if pn is None:
        pn, dp = path_number_table(adj)
    q = pn[(1 << n) - 1]
    k = max(1, (2 * q) // 3)
    path = longest_path(adj, dp, order=k)
    if not path:
        path = longest_path(adj, dp)
    seed = 0
    for v in path:
        seed |= 1 << v
    return layer_parity_partition(adj, seed)


# ---------------------------------------------------------------- heuristic

def greedy_insert(adj, pn, order=None):
    n = len(adj)
    if order is None:
        order = sorted(range(n), key=lambda v: -adj[v].bit_count())
    A = B = 0
    for v in order:
        va = max(pn[A | (1 << v)], pn[B])
        vb = max(pn[A], pn[B | (1 << v)])
        if va < vb or (va == vb and A.bit_count() <= B.bit_count()):
            A |= 1 << v
        else:
            B |= 1 << v
    return A


def _objective(pn, n, mask):
    full = (1 << n) - 1
    pa, pb = pn[mask], pn[full ^ mask]
    return (max(pa, pb), pa + pb,
            abs(mask.bit_count() - (n - mask.bit_count())))


def local_search(adj, pn, rng, restarts=8, seeds=None):
    n = len(adj)
    full = (1 << n) - 1
    starts = list(seeds or [])
    for _ in range(restarts):
        starts.append(rng.getrandbits(n))
    best_mask, best_obj = None, None
    for start in starts:
        mask = start
        cur = _objective(pn, n, mask)
        improved = True
        while improved:
            improved = False
            # lat mot dinh
            for v in range(n):
                cand = mask ^ (1 << v)
                obj = _objective(pn, n, cand)
                if obj < cur:
                    mask, cur, improved = cand, obj, True
            # hoan doi mot cap hai phia
            in_a = [v for v in range(n) if (mask >> v) & 1]
            in_b = [v for v in range(n) if not (mask >> v) & 1]
            for u in in_a:
                for v in in_b:
                    cand = mask ^ (1 << u) ^ (1 << v)
                    obj = _objective(pn, n, cand)
                    if obj < cur:
                        mask, cur, improved = cand, obj, True
        if best_obj is None or cur < best_obj:
            best_mask, best_obj = mask, cur
    return best_mask


def simulated_annealing(adj, pn, rng, steps=4000, t0=1.5, t1=0.05):
    n = len(adj)
    mask = rng.getrandbits(n)
    cur = _objective(pn, n, mask)
    best_mask, best_obj = mask, cur
    for i in range(steps):
        temp = t0 * (t1 / t0) ** (i / max(1, steps - 1))
        v = rng.randrange(n)
        cand = mask ^ (1 << v)
        obj = _objective(pn, n, cand)
        delta = (obj[0] - cur[0]) * 2 + (obj[1] - cur[1]) * 0.3
        if delta <= 0 or rng.random() < math.exp(-delta / temp):
            mask, cur = cand, obj
            if obj < best_obj:
                best_mask, best_obj = mask, obj
    return best_mask


def random_best(adj, pn, rng, tries=200):
    n = len(adj)
    best, best_val = 0, None
    for _ in range(tries):
        mask = rng.getrandbits(n)
        val = partition_value(pn, n, mask)
        if best_val is None or val < best_val:
            best, best_val = mask, val
    return best


def alternating_partition(adj, order):
    mask = 0
    for i, v in enumerate(order):
        if i % 2 == 0:
            mask |= 1 << v
    return mask


def bfs_order(adj, root=0):
    n = len(adj)
    seen = [False] * n
    order = []
    for s in [root] + list(range(n)):
        if seen[s]:
            continue
        dq = deque([s])
        seen[s] = True
        while dq:
            v = dq.popleft()
            order.append(v)
            nxt = adj[v]
            while nxt:
                b = nxt & -nxt
                u = b.bit_length() - 1
                nxt ^= b
                if not seen[u]:
                    seen[u] = True
                    dq.append(u)
    return order


def best_bfs_parity(adj, pn):
    n = len(adj)
    full = (1 << n) - 1
    best, best_val = 0, None
    for s in range(n):
        mask = layer_parity_partition(adj, [s])
        for cand in (mask, full ^ mask):
            val = partition_value(pn, n, cand)
            if best_val is None or val < best_val:
                best, best_val = cand, val
    return best


# ---------------------------------------------------------------- ho do thi

def complete_graph(n):
    return make_graph(n, itertools.combinations(range(n), 2))


def path_graph(n):
    return make_graph(n, [(i, i + 1) for i in range(n - 1)])


def cycle_graph(n):
    return make_graph(n, [(i, (i + 1) % n) for i in range(n)])


def star_graph(n):
    return make_graph(n, [(0, i) for i in range(1, n)])


def binary_tree(n):
    return make_graph(n, [((i - 1) // 2, i) for i in range(1, n)])


def caterpillar(spine, leaves_per=1):
    edges = [(i, i + 1) for i in range(spine - 1)]
    nxt = spine
    for i in range(spine):
        for _ in range(leaves_per):
            edges.append((i, nxt))
            nxt += 1
    return make_graph(nxt, edges)


def grid_graph(rows, cols):
    edges = []
    for r in range(rows):
        for c in range(cols):
            v = r * cols + c
            if c + 1 < cols:
                edges.append((v, v + 1))
            if r + 1 < rows:
                edges.append((v, v + cols))
    return make_graph(rows * cols, edges)


def ladder_graph(rungs):
    return grid_graph(2, rungs)


def wheel_graph(n):
    edges = [(i, i % (n - 1) + 1) for i in range(1, n)]
    edges += [(0, i) for i in range(1, n)]
    return make_graph(n, edges)


def petersen_graph():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    return make_graph(10, edges)


def hypercube(d):
    n = 1 << d
    edges = [(v, v ^ (1 << i)) for v in range(n) for i in range(d)
             if v < v ^ (1 << i)]
    return make_graph(n, edges)


def complete_bipartite(a, b):
    return make_graph(a + b, [(i, a + j) for i in range(a) for j in range(b)])


def windmill(blades, size=3):
    """blades tam giac/clique `size` dinh chung mot dinh trung tam."""
    edges = []
    nxt = 1
    for _ in range(blades):
        vs = [0] + list(range(nxt, nxt + size - 1))
        edges += list(itertools.combinations(vs, 2))
        nxt += size - 1
    return make_graph(nxt, edges)


def book_graph(pages):
    """pages tam giac chung mot canh (0,1)."""
    edges = [(0, 1)]
    for i in range(pages):
        edges += [(0, 2 + i), (1, 2 + i)]
    return make_graph(2 + pages, edges)


def disjoint_cliques(sizes):
    edges = []
    nxt = 0
    for s in sizes:
        edges += [(nxt + i, nxt + j)
                  for i, j in itertools.combinations(range(s), 2)]
        nxt += s
    return make_graph(nxt, edges)


def circulant(n, jumps):
    edges = set()
    for i in range(n):
        for j in jumps:
            u, v = i, (i + j) % n
            if u != v:
                edges.add((min(u, v), max(u, v)))
    return make_graph(n, edges)


def random_gnp(n, p, rng):
    return make_graph(n, [(i, j) for i, j in itertools.combinations(range(n), 2)
                          if rng.random() < p])


def random_tree(n, rng):
    if n == 1:
        return make_graph(1, [])
    prufer = [rng.randrange(n) for _ in range(n - 2)]
    deg = [1] * n
    for x in prufer:
        deg[x] += 1
    import heapq
    leaves = [i for i in range(n) if deg[i] == 1]
    heapq.heapify(leaves)
    edges = []
    for x in prufer:
        leaf = heapq.heappop(leaves)
        edges.append((leaf, x))
        deg[leaf] -= 1
        deg[x] -= 1
        if deg[x] == 1:
            heapq.heappush(leaves, x)
    l1 = heapq.heappop(leaves)
    l2 = heapq.heappop(leaves)
    edges.append((l1, l2))
    return make_graph(n, edges)


def planted_path_chords(n, chord_p, rng, extra_leaves=0):
    """Duong Hamilton trong + day cung ngau nhien + la treo."""
    perm = list(range(n))
    rng.shuffle(perm)
    edges = [(perm[i], perm[i + 1]) for i in range(n - 1)]
    have = {tuple(sorted(e)) for e in edges}
    for i, j in itertools.combinations(range(n), 2):
        if (i, j) not in have and rng.random() < chord_p:
            edges.append((i, j))
    total = n + extra_leaves
    for k in range(extra_leaves):
        edges.append((rng.randrange(n), n + k))
    return make_graph(total, edges)


def split_graph(clique_size, independent_size, p, rng):
    n = clique_size + independent_size
    edges = list(itertools.combinations(range(clique_size), 2))
    for i in range(clique_size):
        for j in range(clique_size, n):
            if rng.random() < p:
                edges.append((i, j))
    return make_graph(n, edges)


def random_chordal(n, p, rng):
    """Do thi chordal qua thu tu loai bo hoan hao: moi dinh noi voi
    mot clique trong cac dinh sau no."""
    edges = set()
    for v in range(n):
        later = list(range(v + 1, n))
        if not later:
            continue
        # chon mot tap con cua later lam hang xom, ep thanh clique
        nbrs = [u for u in later if rng.random() < p]
        for u in nbrs:
            edges.add((v, u))
        for u, w in itertools.combinations(nbrs, 2):
            edges.add((u, w))
    return make_graph(n, edges)


# ---------------------------------------------------------------- doi khang

def hill_climb_adversarial(adj, rng, steps=300, objective="tightness",
                           min_q=0):
    """Lat canh de toi da hoa muc tieu:
    - tightness: opt - ceil(q/2) (dinh ly: <= 0), pha hoa bang -mat do
      (san do thi thua ma van chat);
    - bfs_gap: gia tri BFS parity tot nhat - opt;
    - opt: opt tho (pha hoa bang q nho).
    Tra (adj tot nhat, gia tri muc tieu, lich su).
    """
    n = len(adj)

    def score(g):
        pn, _ = path_number_table(g)
        q = pn[(1 << n) - 1]
        opt, _, _ = optimal_partition(pn, n)
        m = sum(a.bit_count() for a in g) // 2
        if objective == "tightness":
            return (1 if q >= min_q else 0, opt - ceil_half(q), -m, opt, q)
        if objective == "bfs_gap":
            val = partition_value(pn, n, best_bfs_parity(g, pn))
            return (val - opt, opt, q, -m)
        return (opt, -q, -m, q)

    cur_adj = adj
    cur = score(cur_adj)
    best_adj, best = cur_adj, cur
    history = [cur]
    pairs = list(itertools.combinations(range(n), 2))
    for _ in range(steps):
        u, v = pairs[rng.randrange(len(pairs))]
        lst = list(cur_adj)
        lst[u] ^= 1 << v
        lst[v] ^= 1 << u
        cand = tuple(lst)
        s = score(cand)
        if s >= cur:
            cur_adj, cur = cand, s
            if s > best:
                best_adj, best = cand, s
        history.append(best)
    return best_adj, best, history
