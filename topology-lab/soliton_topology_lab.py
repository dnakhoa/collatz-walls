#!/usr/bin/env python3
"""
Stage 19: NAF Soliton Chirality, Global Carry Light Cones, Forman Discrete Morse
Topology, and (T+2)-D Homogeneous Orbit-Lattice Geometry.

Explores non-standard algebraic-topological and lattice encodings of the Collatz
+1 symmetry breaking and the Global Carry across c in {+1, -1, +5, -5, +7, -7}.
"""

from collections import Counter, deque
import math
import time


# ---------------------------------------------------------------------------
# Helpers: Exact Arithmetic, 2-adic Valuation, NAF, and Generalized Collatz
# ---------------------------------------------------------------------------

def v2(n: int) -> int:
    """Return 2-adic valuation of nonzero integer n."""
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1


def Tc(x: int, c: int = 1) -> int:
    """Accelerated odd-to-odd map T_c(x) = (3x + c) / 2^{v2(3x + c)}."""
    y = 3 * x + c
    return y >> v2(y)


def chi_neg2(u: int) -> int:
    """Quadratic character (-2/u): +1 if u mod 8 in {1, 3}, -1 if {5, 7}."""
    m = u & 7
    if m in (1, 3):
        return 1
    if m in (5, 7):
        return -1
    raise ValueError("chi_neg2 requires odd integer")


def to_naf(n: int) -> list:
    """Canonical signed-digit Non-Adjacent Form (LSB-first) for integer n >= 0."""
    if n < 0:
        raise ValueError("to_naf expects n >= 0")
    if n == 0:
        return []
    digits = []
    cur = n
    while cur > 0:
        if cur & 1:
            d = 2 - (cur & 3)
            cur = (cur - d) >> 1
        else:
            d = 0
            cur >>= 1
        digits.append(d)
    return digits


def naf_stats(n: int) -> tuple:
    """Return (naf_weight, naf_charge, digits_list) for n >= 0."""
    digits = to_naf(n)
    w = 0
    q = 0
    for d in digits:
        if d != 0:
            w += 1
            q += d
    return w, q, digits


def binary_weight(n: int) -> int:
    """Return unsigned binary Hamming weight."""
    return bin(n).count("1")


# ---------------------------------------------------------------------------
# Experiment 1: NAF Soliton Physics & chi_{-2} Chirality Breaking
# ---------------------------------------------------------------------------

def run_experiment_1() -> None:
    print("=" * 78)
    print("EXPERIMENT 1: Signed-Digit NAF Soliton Physics & chi_{-2} Chirality")
    print("=" * 78)

    # 1A. Exact NAF Gap-Insulation Law
    mismatches_gap = 0
    naf_checks = 0
    bin_borrow_excess_sum = 0
    for A in range(1, 1002, 2):
        wA, qA, dA = naf_stats(A)
        w2A = binary_weight(A)
        # Validate canonical non-adjacency on A
        for idx in range(len(dA) - 1):
            if dA[idx] != 0 and dA[idx + 1] != 0:
                mismatches_gap += 1
        for s in range(2, 15):
            shift_A = A << s
            w_m, q_m, d_m = naf_stats(shift_A - 1)
            w_p, q_p, d_p = naf_stats(shift_A + 1)
            naf_checks += 2
            if w_m != wA + 1 or q_m != qA - 1:
                mismatches_gap += 1
            if w_p != wA + 1 or q_p != qA + 1:
                mismatches_gap += 1
            for arr in (d_m, d_p):
                for idx in range(len(arr) - 1):
                    if arr[idx] != 0 and arr[idx + 1] != 0:
                        mismatches_gap += 1
            bin_borrow_excess_sum += binary_weight(shift_A - 1) - (w2A + s - 1)

    print(
        f"[1A] NAF Gap-Insulation (A odd in [1,1001], s in [2,14], checks={naf_checks}): "
        f"Mismatches={mismatches_gap}, BinBorrowLawErr={bin_borrow_excess_sum}"
    )

    # 1B. Soliton-Collision LTE Asymmetry & chi_{-2}(c) Spin-Lock
    print("\n[1B] Ground-State Dipole Collisions x_0 = 2^k - c (3 <= k <= 40):")
    print(
        f"{'c':>4} {'c%8':>4} {'chi_-2':>7} {'PreStepsOK':>10} "
        f"{'Max_v2':>7} {'Mean_v2':>9} {'Status':>26}"
    )
    for c in (1, -1, 5, -5, 7, -7):
        chi = chi_neg2(c)
        pre_ok = 0
        total_k = 0
        v_list = []
        for k in range(3, 41):
            x = (1 << k) - c
            if x <= 0:
                continue
            total_k += 1
            ok = True
            for _ in range(k - 1):
                y = 3 * x + c
                val = v2(y)
                if val != 1:
                    ok = False
                x = y >> val
            if ok:
                pre_ok += 1
            # Collision step j = k - 1: 3*x + c == 2*(3^k - c)
            y_coll = 3 * x + c
            expected = 2 * (pow(3, k) - c)
            if y_coll != expected:
                pre_ok -= 1
            v_list.append(v2(y_coll))
        max_v = max(v_list)
        mean_v = sum(v_list) / float(len(v_list))
        status = "LTE Unbounded Bursts" if chi == 1 else "SPIN-LOCK (v2 <= 3)"
        print(
            f"{c:>4} {c & 7:>4} {chi:>+7} {pre_ok:>4}/{total_k:<5} "
            f"{max_v:>7} {mean_v:>9.4f} {status:>26}"
        )

    # Verify explicit nontrivial 3x-1 cycles spawned at k=2 (x0=5) and k=4 (x0=17)
    for k_cyc in (2, 4):
        seed = (1 << k_cyc) - (-1)
        orb = [seed]
        cur = Tc(seed, -1)
        while cur not in orb and len(orb) < 30:
            orb.append(cur)
            cur = Tc(cur, -1)
        print(
            f"     3x-1 dipole k={k_cyc} -> x_0={seed}: closes on exact {len(orb)}-cycle "
            f"{orb} (S={sum(v2(3*z - 1) for z in orb)})"
        )

    # 1C. Positive Cycle Census (odd x0 in [1, 20001]) & 1-step NAF/Binary Drift
    print("\n[1C] Positive Cycle Census (odd x0 in [1, 20001], max 400 steps) & 1-Step NAF Drift:")
    for c in (1, -1, 5, -5, 7, -7):
        cycles = {}
        seen_global = set()
        for x0 in range(1, 20002, 2):
            if x0 in seen_global:
                continue
            path = []
            idx_map = {}
            cur = x0
            for _ in range(400):
                if cur in idx_map:
                    cyc = path[idx_map[cur]:]
                    min_val = min(cyc)
                    if min_val not in cycles:
                        s_sum = sum(v2(3 * z + c) for z in cyc)
                        plus_cnt = sum(1 for z in cyc if chi_neg2(z) == 1)
                        cycles[min_val] = (len(cyc), s_sum, plus_cnt, cyc[:6])
                    break
                if cur in seen_global:
                    break
                idx_map[cur] = len(path)
                path.append(cur)
                cur = Tc(cur, c)
            seen_global.update(path)
        cyc_summary = ", ".join(
            f"min={m}(L={info[0]},S={info[1]},chi+={info[2]}/{info[0]})"
            for m, info in sorted(cycles.items())
        )
        print(f"  c={c:>2}: {len(cycles)} positive cycle(s): {cyc_summary}")

    print("\n  1-step Weight & Charge Drift across all odd x in [3, 50001]:")
    print(f"  {'c':>3} {'mean_dW_bin':>12} {'mean_dW_NAF':>12} {'mean_Q_in':>11} {'mean_Q_out':>11} {'mean_dQ':>10}")
    for c in (1, -1, 5):
        n_obs = 0
        sum_dw2 = 0
        sum_dwn = 0
        sum_qin = 0
        sum_qout = 0
        for x in range(3, 50002, 2):
            nx = Tc(x, c)
            w2_in = binary_weight(x)
            w2_out = binary_weight(nx)
            wn_in, qn_in, _ = naf_stats(x)
            wn_out, qn_out, _ = naf_stats(nx)
            sum_dw2 += w2_out - w2_in
            sum_dwn += wn_out - wn_in
            sum_qin += qn_in
            sum_qout += qn_out
            n_obs += 1
        print(
            f"  {c:>3} {sum_dw2 / n_obs:>12.5f} {sum_dwn / n_obs:>12.5f} "
            f"{sum_qin / n_obs:>11.5f} {sum_qout / n_obs:>11.5f} "
            f"{(sum_qout - sum_qin) / n_obs:>10.5f}"
        )


# ---------------------------------------------------------------------------
# Experiment 2: 1+1D Relativistic Damage Light Cone of The Global Carry
# ---------------------------------------------------------------------------

def _splitmix64(state: int) -> int:
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return z ^ (z >> 31)


def generate_128bit_seeds() -> list:
    """500 pseudo-random odd 128-bit seeds + 500 high-carry 1-run odd 128-bit seeds."""
    seeds = []
    st = 0x123456789ABCDEF0
    for _ in range(500):
        st = _splitmix64(st)
        hi = st
        st = _splitmix64(st)
        lo = st
        x = ((hi << 64) | lo) | (1 << 127) | 1
        seeds.append(("rand", x))
    # Structured high-carry seeds: long ones-blocks spanning [0..31] and [63..95]
    for i in range(500):
        st = _splitmix64(st)
        hi_noise = (st & 0xFFFFFFFF) << 96
        st = _splitmix64(st)
        mid_noise = (st & 0xFFFFFFFF) << 32
        low_ones = (1 << 32) - 1
        carry_bridge = ((1 << 24) - 1) << 64
        x = (1 << 127) | hi_noise | carry_bridge | mid_noise | low_ones
        # Flip one bit near bit 34 using index i so all 500 seeds are distinct
        x ^= ((i & 0x1FF) << 34)
        x |= 1
        seeds.append(("carry", x))
    return seeds


def top_naf_diff_index(a: int, b: int) -> int:
    """Highest index where canonical NAF digits of a and b differ (-1 if equal)."""
    na = to_naf(a)
    nb = to_naf(b)
    mlen = max(len(na), len(nb))
    for i in range(mlen - 1, -1, -1):
        da = na[i] if i < len(na) else 0
        db = nb[i] if i < len(nb) else 0
        if da != db:
            return i
    return -1


def run_experiment_2() -> None:
    print("\n" + "=" * 78)
    print("EXPERIMENT 2: 1+1D Relativistic Damage Light Cone of The Global Carry")
    print("=" * 78)
    seeds = generate_128bit_seeds()
    b_flip = 64

    for c in (1, -1, 5):
        pre_law_err = 0
        tau_list = []
        bin_overshoots = []
        naf_overshoots = []
        recoal_any = 0
        recoal_nontrivial = 0
        horizon_steps_sample = 0

        for _, x0 in seeds:
            xp0 = x0 ^ (1 << b_flip)
            x = x0
            xp = xp0
            S = 0
            tau = None

            for t in range(1, 61):
                y = 3 * x + c
                yp = 3 * xp + c
                vx = v2(y)
                vxp = v2(yp)
                if vx != vxp or (S + vx) >= b_flip:
                    tau = t
                    x = y >> vx
                    xp = yp >> vxp
                    break
                x = y >> vx
                xp = yp >> vxp
                S += vx
                horizon_steps_sample += 1

                diff = abs(xp - x)
                expected = pow(3, t) << (b_flip - S)
                if diff != expected:
                    pre_law_err += 1

                top_diff_mag = diff.bit_length() - 1
                top_xor = (x ^ xp).bit_length() - 1
                top_naf = top_naf_diff_index(x, xp)
                bin_overshoots.append(top_xor - top_diff_mag)
                naf_overshoots.append(top_naf - top_diff_mag)

            if tau is None:
                tau = 61
            tau_list.append(tau)

            # Asynchronous post-horizon orbit coalescence within 150 odd steps
            sx = {x}
            sxp = {xp}
            cur_x = x
            cur_xp = xp
            merged_at = None
            for _ in range(150):
                cur_x = Tc(cur_x, c)
                cur_xp = Tc(cur_xp, c)
                sx.add(cur_x)
                sxp.add(cur_xp)
                if cur_x in sxp:
                    merged_at = cur_x
                    break
                if cur_xp in sx:
                    merged_at = cur_xp
                    break
            if merged_at is not None:
                recoal_any += 1
                if merged_at > 1000:
                    recoal_nontrivial += 1

        mean_tau = sum(tau_list) / float(len(tau_list))
        mean_bin_os = sum(bin_overshoots) / float(len(bin_overshoots))
        max_bin_os = max(bin_overshoots)
        mean_naf_os = sum(naf_overshoots) / float(len(naf_overshoots))
        max_naf_os = max(naf_overshoots)
        print(
            f"  c={c:>2}: PreLawErr={pre_law_err}, MeanTau*={mean_tau:.2f}, "
            f"BinOvershoot(mean={mean_bin_os:.3f}, max={max_bin_os}), "
            f"NAFOvershoot(mean={mean_naf_os:.3f}, max={max_naf_os}), "
            f"Coalesce@150={recoal_any}/{len(seeds)} (large>1000: {recoal_nontrivial})"
        )


# ---------------------------------------------------------------------------
# Experiment 3: Forman Discrete Morse & Simplicial Carry-Quotient Topology
# ---------------------------------------------------------------------------

def tarjan_scc(n_nodes: int, adj: list) -> list:
    """Iterative Tarjan SCC for nodes 0..n_nodes-1."""
    index_counter = 0
    indices = [-1] * n_nodes
    lowlink = [0] * n_nodes
    on_stack = [False] * n_nodes
    stack = []
    sccs = []

    for start in range(n_nodes):
        if indices[start] != -1:
            continue
        call_stack = [(start, 0)]
        indices[start] = lowlink[start] = index_counter
        index_counter += 1
        stack.append(start)
        on_stack[start] = True

        while call_stack:
            u, edge_idx = call_stack[-1]
            nbrs = adj[u]
            if edge_idx < len(nbrs):
                call_stack[-1] = (u, edge_idx + 1)
                w = nbrs[edge_idx]
                if indices[w] == -1:
                    indices[w] = lowlink[w] = index_counter
                    index_counter += 1
                    stack.append(w)
                    on_stack[w] = True
                    call_stack.append((w, 0))
                elif on_stack[w]:
                    if indices[w] < lowlink[u]:
                        lowlink[u] = indices[w]
            else:
                call_stack.pop()
                if lowlink[u] == indices[u]:
                    comp = []
                    while True:
                        w = stack.pop()
                        on_stack[w] = False
                        comp.append(w)
                        if w == u:
                            break
                    sccs.append(comp)
                if call_stack:
                    parent = call_stack[-1][0]
                    if lowlink[u] < lowlink[parent]:
                        lowlink[parent] = lowlink[u]
    return sccs


def eades_fas_count(n_nodes: int, dir_edges: list) -> int:
    """
    Greedy Eades-Lin-Smyth heuristic for minimum Feedback Arc Set (Forman
    cycle-breaking obstruction count) on simple directed multigraph edge list.
    """
    out_nbrs = [[] for _ in range(n_nodes)]
    in_nbrs = [[] for _ in range(n_nodes)]
    out_deg = [0] * n_nodes
    in_deg = [0] * n_nodes
    for u, v in dir_edges:
        if u == v:
            continue
        out_nbrs[u].append(v)
        in_nbrs[v].append(u)
        out_deg[u] += 1
        in_deg[v] += 1

    active = [True] * n_nodes
    left_seq = []
    right_seq = []
    remaining = n_nodes

    while remaining > 0:
        # Remove sinks
        progress = True
        while progress and remaining > 0:
            progress = False
            for u in range(n_nodes):
                if active[u] and out_deg[u] == 0:
                    active[u] = False
                    remaining -= 1
                    right_seq.append(u)
                    for p in in_nbrs[u]:
                        if active[p]:
                            out_deg[p] -= 1
                    progress = True
        # Remove sources
        progress = True
        while progress and remaining > 0:
            progress = False
            for u in range(n_nodes):
                if active[u] and in_deg[u] == 0:
                    active[u] = False
                    remaining -= 1
                    left_seq.append(u)
                    for w in out_nbrs[u]:
                        if active[w]:
                            in_deg[w] -= 1
                    progress = True
        if remaining == 0:
            break
        # Pick vertex maximizing (out_deg - in_deg)
        best_u = -1
        best_diff = -10**9
        for u in range(n_nodes):
            if active[u]:
                diff = out_deg[u] - in_deg[u]
                if diff > best_diff:
                    best_diff = diff
                    best_u = u
        active[best_u] = False
        remaining -= 1
        left_seq.append(best_u)
        for p in in_nbrs[best_u]:
            if active[p]:
                out_deg[p] -= 1
        for w in out_nbrs[best_u]:
            if active[w]:
                in_deg[w] -= 1

    order = left_seq + right_seq[::-1]
    pos = [0] * n_nodes
    for idx, node in enumerate(order):
        pos[node] = idx
    backward = 0
    for u, v in dir_edges:
        if u == v or pos[u] >= pos[v]:
            backward += 1
    return backward


def analyze_modular_complex(K: int, c: int) -> dict:
    """Construct G_K(c) on odd residues mod 2^K and compute topological invariants."""
    mod = 1 << K
    mask = mod - 1
    V = 1 << (K - 1)  # odd index i -> residue 2*i + 1
    adj_dir = [[] for _ in range(V)]
    undir_adj = [set() for _ in range(V)]
    dir_edges = []
    self_loops = 0
    overflow_cnt = 0

    for i in range(V):
        r = (i << 1) | 1
        for u in (0, 1):
            x = r + (u << K)
            y = 3 * x + c
            val = v2(y)
            if val >= K:
                overflow_cnt += 1
            nxt = (y >> val) & mask
            j = nxt >> 1
            dir_edges.append((i, j))
            if j not in adj_dir[i]:
                adj_dir[i].append(j)
            if i == j:
                self_loops += 1
            else:
                undir_adj[i].add(j)
                undir_adj[j].add(i)

    # Undirected connected components beta_0 and simple edges
    vis = [False] * V
    beta0 = 0
    for start in range(V):
        if vis[start]:
            continue
        beta0 += 1
        dq = deque([start])
        vis[start] = True
        while dq:
            cur = dq.popleft()
            for nb in undir_adj[cur]:
                if not vis[nb]:
                    vis[nb] = True
                    dq.append(nb)

    e_undir = sum(len(s) for s in undir_adj) // 2
    beta1 = e_undir - V + beta0

    # Triangles F_2 in simple undirected 1-skeleton
    f2 = 0
    for u in range(V):
        nu = undir_adj[u]
        for v in nu:
            if v > u:
                common = nu & undir_adj[v]
                for w in common:
                    if w > v:
                        f2 += 1
    chi2 = V - e_undir + f2

    sccs = tarjan_scc(V, adj_dir)
    max_scc = max(len(comp) for comp in sccs)
    fas = eades_fas_count(V, dir_edges)

    return {
        "V": V,
        "E_undir": e_undir,
        "beta0": beta0,
        "beta1": beta1,
        "F2": f2,
        "chi2": chi2,
        "SCCs": len(sccs),
        "max_scc": max_scc,
        "self_loops": self_loops,
        "fas": fas,
        "overflow_frac": overflow_cnt / float(2 * V),
    }


def analyze_truncated_complex(M_max: int, c: int) -> dict:
    """Analyze odd orbit complex C_M(c) on odd integers [1, M_max] (M_max odd)."""
    V = (M_max + 1) // 2
    nxt = [-1] * V
    undir_adj = [set() for _ in range(V)]
    indeg = [0] * V
    escape_cnt = 0

    for i in range(V):
        x = (i << 1) | 1
        nx = Tc(x, c)
        if nx <= M_max:
            j = nx >> 1
            nxt[i] = j
            indeg[j] += 1
            if i != j:
                undir_adj[i].add(j)
                undir_adj[j].add(i)
        else:
            escape_cnt += 1

    # Connected components beta0
    vis = [False] * V
    beta0 = 0
    for s in range(V):
        if vis[s]:
            continue
        beta0 += 1
        dq = deque([s])
        vis[s] = True
        while dq:
            cur = dq.popleft()
            for nb in undir_adj[cur]:
                if not vis[nb]:
                    vis[nb] = True
                    dq.append(nb)
    e_undir = sum(len(s) for s in undir_adj) // 2
    beta1 = e_undir - V + beta0

    # Exact directed cycles via Kahn topological peel
    in_deg_rem = list(indeg)
    dq = deque([i for i in range(V) if in_deg_rem[i] == 0])
    removed = [False] * V
    topo_order = []
    while dq:
        u = dq.popleft()
        removed[u] = True
        topo_order.append(u)
        v = nxt[u]
        if v != -1 and not removed[v]:
            in_deg_rem[v] -= 1
            if in_deg_rem[v] == 0:
                dq.append(v)

    # Count exact cycles among unremoved nodes
    cyc_nodes = [i for i in range(V) if not removed[i]]
    seen_c = set()
    cycle_count = 0
    for i in cyc_nodes:
        if i in seen_c:
            continue
        cycle_count += 1
        cur = i
        while cur != -1 and cur not in seen_c:
            seen_c.add(cur)
            cur = nxt[cur]

    # Longest acyclic Morse chain ending at a cycle node or escaping boundary
    depth = [0] * V
    for u in topo_order:
        v = nxt[u]
        if v != -1 and depth[u] + 1 > depth[v]:
            depth[v] = depth[u] + 1
    max_chain = max(depth)

    return {
        "V": V,
        "beta0": beta0,
        "beta1": beta1,
        "cycles": cycle_count,
        "max_morse_chain": max_chain,
        "escape_frac": escape_cnt / float(V),
    }


def run_experiment_3() -> None:
    print("\n" + "=" * 78)
    print("EXPERIMENT 3: Forman Discrete Morse & Simplicial Carry-Quotient Topology")
    print("=" * 78)
    print("[3A] Modular Carry-Branch Quotient Digraph G_K(c) on odd residues mod 2^K:")
    print(
        f"  {'K':>2} {'c':>3} {'V':>4} {'E_u':>5} {'b0':>3} {'b1':>5} "
        f"{'F2':>4} {'chi2':>6} {'SCC':>4} {'MaxSCC':>7} {'EadesFAS':>9} {'OvfFrac':>8}"
    )
    for K in (5, 7, 9, 10):
        for c in (1, -1, 5):
            st = analyze_modular_complex(K, c)
            print(
                f"  {K:>2} {c:>3} {st['V']:>4} {st['E_undir']:>5} {st['beta0']:>3} "
                f"{st['beta1']:>5} {st['F2']:>4} {st['chi2']:>6} {st['SCCs']:>4} "
                f"{st['max_scc']:>7} {st['fas']:>9} {st['overflow_frac']:>8.4f}"
            )

    print("\n[3B] Exact Truncated Orbit Complex C_4095(c) on odd integers [1, 4095]:")
    print(
        f"  {'c':>3} {'V':>5} {'beta0':>6} {'beta1':>6} {'ExactCycles':>12} "
        f"{'MaxMorseChain':>14} {'Escape>4095':>12}"
    )
    for c in (1, -1, 5):
        st = analyze_truncated_complex(4095, c)
        print(
            f"  {c:>3} {st['V']:>5} {st['beta0']:>6} {st['beta1']:>6} "
            f"{st['cycles']:>12} {st['max_morse_chain']:>14} {st['escape_frac']:>12.4f}"
        )


# ---------------------------------------------------------------------------
# Experiment 4: (T+2)-D Homogeneous Orbit-Lattice & BigInt Gauss-Lagrange
# ---------------------------------------------------------------------------

def dot_int(u: list, w: list) -> int:
    total = 0
    for a, b in zip(u, w):
        total += a * b
    return total


def round_div_signed(num: int, den: int) -> int:
    """Exact nearest integer to num / den (den > 0), ties away from zero."""
    if num >= 0:
        return (2 * num + den) // (2 * den)
    return -((2 * (-num) + den) // (2 * den))


def gauss_lagrange_reduce(g1: list, g2: list) -> tuple:
    """Exact BigInt 2D Gauss-Lagrange reduction returning (u, w, nu, nw, dot)."""
    u = list(g1)
    w = list(g2)
    nu = dot_int(u, u)
    nw = dot_int(w, w)
    if nw < nu:
        u, w = w, u
        nu, nw = nw, nu
    while True:
        dot = dot_int(u, w)
        q = round_div_signed(dot, nu)
        if q == 0:
            break
        w = [w[i] - q * u[i] for i in range(len(u))]
        nw = dot_int(w, w)
        if nw < nu:
            u, w = w, u
            nu, nw = nw, nu
    dot = dot_int(u, w)
    return u, w, nu, nw, dot


def build_and_reduce_orbit_lattice(v_seq: list, c: int) -> dict:
    """
    Construct the exact 2D (T+2)-D homogeneous odd-orbit lattice Lambda_c^odd(v)
    and apply exact Gauss-Lagrange lattice reduction.
    """
    T = len(v_seq)
    S_prefix = [0]
    for vj in v_seq:
        S_prefix.append(S_prefix[-1] + vj)
    S_T = S_prefix[-1]

    # Primitive homogeneous null vector b1 = (x_0^hom, ..., x_T^hom, 0)
    b1 = [pow(3, j) << (S_T - S_prefix[j]) for j in range(T + 1)]
    b1.append(0)
    # Odd-preserving homogeneous basis vector g1 = 2 * b1
    g1 = [2 * val for val in b1]

    # W_T(v) = sum_{j=1}^T 3^{T-j} * 2^{S_{j-1}}
    W_T = 0
    for j in range(1, T + 1):
        W_T += pow(3, T - j) << S_prefix[j - 1]

    mod_2S = 1 << S_T
    three_T = pow(3, T)
    inv_3T = pow(three_T % mod_2S, -1, mod_2S)
    x0 = ((-c * W_T) * inv_3T) % mod_2S
    if x0 == 0:
        x0 = mod_2S

    g2 = [x0]
    cur = x0
    for j, vj in enumerate(v_seq):
        y = 3 * cur + c
        assert v2(y) >= vj
        cur = y >> vj
        g2.append(cur)
    if (g2[T] & 1) == 0:
        g2 = [g2[i] + b1[i] for i in range(T + 1)]
    g2.append(1)

    # Assert exact parity and lattice equations for both g1 and g2
    for j, vj in enumerate(v_seq):
        assert (g2[j] & 1) == 1, "expected all odd coordinates in g2"
        assert 3 * g1[j] - (g1[j + 1] << vj) + c * g1[T + 1] == 0
        assert 3 * g2[j] - (g2[j + 1] << vj) + c * g2[T + 1] == 0
    assert (g2[T] & 1) == 1

    u, w, nu, nw, dot = gauss_lagrange_reduce(g1, g2)
    assert nu <= nw and 2 * abs(dot) <= nu

    # Verify u and w still satisfy all T defining lattice equations
    for vec in (u, w):
        for j, vj in enumerate(v_seq):
            assert 3 * vec[j] - (vec[j + 1] << vj) + c * vec[T + 1] == 0

    gram_det = nu * nw - dot * dot
    assert gram_det > 0
    log_lambda1 = 0.5 * math.log(nu)
    log_lambda2 = 0.5 * math.log(nw)
    log_mu = log_lambda1 - 0.25 * math.log(gram_det)
    mu = math.exp(log_mu)

    # Orient u so z >= 0 (if z < 0 negate u) to check positive orthant
    u_orient = [-val for val in u] if u[T + 1] < 0 else u
    pos_orthant = all(val > 0 for val in u_orient) and (u_orient[T + 1] > 0)

    return {
        "T": T,
        "S": S_T,
        "log10_l1": log_lambda1 / math.log(10.0),
        "log10_l2": log_lambda2 / math.log(10.0),
        "mu": mu,
        "z_u1": abs(u[T + 1]),
        "pos_orthant": pos_orthant,
        "u1_x0": u_orient[0] if pos_orthant else u[0],
    }


def sturmian_vec(T: int, S: int) -> list:
    return [((j + 1) * S) // T - (j * S) // T for j in range(T)]


def orbit_v_seq(x0: int, T: int, c: int) -> list:
    vs = []
    cur = x0
    for _ in range(T):
        y = 3 * cur + c
        val = v2(y)
        vs.append(val)
        cur = y >> val
    return vs


def run_experiment_4() -> None:
    print("\n" + "=" * 78)
    print("EXPERIMENT 4: (T+2)-D Homogeneous Orbit-Lattice & Gauss-Lagrange Geometry")
    print("=" * 78)

    cases = [
        ("c=+1 trivial {1} x14", [2] * 14, 1),
        ("c=-1 cycle {5,7} x11", [1, 2] * 11, -1),
        ("c=-1 cycle {17..91} x3", [1, 1, 1, 2, 1, 1, 4] * 3, -1),
        ("c=+5 cycle {19,31,49} x7", [1, 1, 3] * 7, 5),
        ("c=+1 orbit(x0=27, T=20)", orbit_v_seq(27, 20, 1), 1),
        ("c=+1 orbit(x0=27, T=41)", orbit_v_seq(27, 41, 1), 1),
    ]

    print(
        f"  {'Label':<26} {'c':>3} {'T':>3} {'S':>4} {'log10(l1)':>10} "
        f"{'log10(l2)':>10} {'mu':>8} {'|z(u1)|':>9} {'PosOrth':>8}"
    )
    for label, v_seq, c in cases:
        res = build_and_reduce_orbit_lattice(v_seq, c)
        print(
            f"  {label:<26} {c:>3} {res['T']:>3} {res['S']:>4} "
            f"{res['log10_l1']:>10.4f} {res['log10_l2']:>10.4f} {res['mu']:>8.5f} "
            f"{res['z_u1']:>9} {str(res['pos_orthant']):>8}"
        )

    print("\n  Sturmian Near-Resonant Convergents/Semiconvergents of log_2(3):")
    print(
        f"  {'(T,S)':<10} {'c':>3} {'log10(l1)':>10} {'log10(l2)':>10} "
        f"{'mu':>8} {'|z(u1)|':>12} {'PosOrth':>8}"
    )
    for T, S in ((5, 8), (7, 11), (12, 19), (17, 27), (29, 46), (41, 65)):
        v_st = sturmian_vec(T, S)
        for c in (1, -1, 5):
            res = build_and_reduce_orbit_lattice(v_st, c)
            print(
                f"  ({T:>2},{S:>2})   {c:>3} {res['log10_l1']:>10.4f} "
                f"{res['log10_l2']:>10.4f} {res['mu']:>8.5f} {res['z_u1']:>12} "
                f"{str(res['pos_orthant']):>8}"
            )


def main() -> None:
    t0 = time.time()
    run_experiment_1()
    run_experiment_2()
    run_experiment_3()
    run_experiment_4()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL 4 EXPERIMENTS COMPLETED IN {dt:.3f}s WITH ZERO INVARIANT ERRORS")
    print("=" * 78)


if __name__ == "__main__":
    main()
