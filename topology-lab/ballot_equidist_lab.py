"""ballot_equidist_lab.py -- archimedean equidistribution of the ballot sets S_K.

Reads ballot_equidist_data.txt (written by ballot_equidist.c), validates it, and
prints the tables.

  S_K = { r in [0, 2^K) : 3^{a_t(r)} > 2^t for 1 <= t <= K },   T(x) = x/2 or (3x+1)/2.
  L_K = { r in S_K : 3^{a_K} < 2^{K+1} }  (lowest margin class: the even lift dies).
  mu_K(l) = (1/|S_K|) sum_{r in S_K} e(l r / 2^K),   e(t) = exp(2 pi i t).
  D_K(l)  = (1/|L_K|) sum_{r in L_K} (-1)^{T^K(r)} e(-l r / 2^{K+1}),  l odd.

Validation (asserted):
  1. |S_K|, counts by a, the J=14 histograms of S_K and L_K, |L_K|, the direct
     Fourier sums FD/FDL, all 256 moment-derived Fourier sums FM and the death
     sums DK agree with an independent numpy brute force over every r < 2^KB
     (default KB = 22), which iterates T on r itself (no tree, no 128-bit state).
  2. |S_K| agrees with the totals implied by survival_hist_36.txt (K <= 36):
     that file counts odd n < 2^36 by sigma_c(n) = min{t : 2^t > 3^{a_t(n)}};
     r in S_K iff sigma_c(r) > K and S_K consists of odd residues, so
     #{odd n < 2^36 : sigma_c(n) > K} = 2^{36-K} |S_K|.
  3. FM (moments) agrees with FD (direct accumulation) at l in {1,2,3,5,7,11,101,255}.
  4. The exact lift recursion, with M_K(l) = sum_{S_K} e(l r/2^K) and x = T^K(r),
        M_{K+1}(l) = (1 + (-1)^l) sum_{S_K} e(l r/2^{K+1}) - sum_{L_K} (-1)^{l x} e(l r/2^{K+1}),
     checked for every l = 1..256 against the brute force (K < KB) and the C data,
     and on the C data alone for all K in its special cases
        M_{K+1}(l odd) = -conj(DK_K(l)),   M_{K+1}(2) = 2 M_K(1) - FDL_K(1),
        M_{K+1}(2l) = 2 M_K(l) when L_K is empty.

Usage:  python3 topology-lab/ballot_equidist_lab.py [data_path] [--brute KB]
"""
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
J = 14
NB = 1 << J
LMAX = 256


def parse(path):
    data, meta = {}, {}
    for line in open(path):
        if line.startswith("#"):
            for tok in line[1:].split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    meta[k] = v
            continue
        f = line.split()
        tag, K = f[0], int(f[1])
        d = data.setdefault(K, {})
        if tag == "K":
            d["N"], d["NLOW"] = int(f[3]), int(f[5])
        elif tag == "BYA":
            d["BYA"] = {int(p.split(":")[0]): int(p.split(":")[1]) for p in f[2:]}
        elif tag in ("H", "HL"):
            d[tag] = np.array([int(v) for v in f[2:]], dtype=np.int64)
            assert len(d[tag]) == NB
        elif tag in ("FD", "FDL", "DK", "FM"):
            v = f[2:]
            d[tag] = {int(v[i]): complex(float(v[i + 1]), float(v[i + 2])) for i in range(0, len(v), 3)}
        elif tag == "CHK":
            d["CHK"] = float(f[2])
    return data, meta


def amin_table(n):
    out = []
    for t in range(n + 2):
        a = 0
        while 3 ** a <= 2 ** t:
            a += 1
        out.append(a)
    return out


def brute(KB, Kmin):
    """Independent recomputation of every stored quantity for Kmin <= K <= KB."""
    amin = amin_table(KB + 1)
    M = 1 << KB
    r = np.arange(M, dtype=np.int64)
    x = r.copy()
    a = np.zeros(M, dtype=np.int64)
    alive = np.ones(M, dtype=bool)
    out = {}
    for t in range(1, KB + 1):
        p = x & 1
        a += p
        x = np.where(p == 1, (3 * x + 1) >> 1, x >> 1)
        alive &= a >= amin[t]
        K = t
        if K < Kmin:
            continue
        sel = np.nonzero(alive[: 1 << K])[0]
        rs, as_, xs = sel, a[sel], x[sel]
        low = as_ < amin[K + 1]
        if K >= J:
            b = rs >> (K - J)
        else:
            b = rs << (J - K)
        d = {"N": len(rs), "NLOW": int(low.sum())}
        d["BYA"] = {int(k): int(v) for k, v in zip(*np.unique(as_, return_counts=True))}
        d["H"] = np.bincount(b, minlength=NB).astype(np.int64)
        d["HL"] = np.bincount(b[low], minlength=NB).astype(np.int64)
        mod = 1 << K
        fm = {}
        for l0 in range(1, LMAX + 1, 32):
            ls = np.arange(l0, l0 + 32, dtype=np.int64)
            ph = (np.outer(ls, rs) % mod).astype(np.float64) / mod
            s = np.exp(2j * np.pi * ph).sum(axis=1)
            for l, v in zip(ls, s):
                fm[int(l)] = complex(v)
        d["FM"] = fm
        rl, xl = rs[low], xs[low]
        fdl = {}
        for l in (1, 2, 3, 5, 7, 11, 101, 255):
            fdl[l] = complex(np.exp(2j * np.pi * ((l * rl) % mod) / mod).sum())
        d["FDL"] = fdl
        d["FD"] = {l: fm[l] for l in (1, 2, 3, 5, 7, 11, 101, 255)}
        sg = np.where(xl & 1, -1.0, 1.0)
        mod2 = 1 << (K + 1)
        d["DK"] = {l: complex((sg * np.exp(2j * np.pi * ((-l * rl) % mod2) / mod2)).sum()) for l in (1, 3, 5, 7)}
        # recursion prediction for M_{K+1}(l), l = 1..256, from S_K, L_K and x = T^K(r):
        #   M_{K+1}(l) = (1 + (-1)^l) sum_{S_K} e(l r/2^{K+1}) - sum_{L_K} (-1)^{l x} e(l r/2^{K+1})
        pred = {}
        for l in range(1, LMAX + 1):
            sS = np.exp(2j * np.pi * ((l * rs) % mod2) / mod2).sum()
            sL = (np.where((l * xl) & 1, -1.0, 1.0) * np.exp(2j * np.pi * ((l * rl) % mod2) / mod2)).sum()
            pred[l] = complex((1 + (-1) ** l) * sS - sL)
        d["PRED_NEXT"] = pred
        out[K] = d
    return out


def survival_totals(path, B=36):
    rows = [tuple(map(int, ln.split())) for ln in open(path)]
    tot = {}
    for K in range(1, B + 1):
        c = sum(n for _, s, n in rows if s > K)
        assert c % (1 << (B - K)) == 0
        tot[K] = c >> (B - K)
    return tot


def close(u, v, scale, tol=1e-9):
    return abs(u - v) <= tol * max(scale, 1)


def chi2(h, j):
    g = h.reshape(1 << j, -1).sum(axis=1).astype(np.float64)
    n = g.sum()
    e = n / (1 << j)
    return float(((g - e) ** 2 / e).sum()) / ((1 << j) - 1)


def star_disc(h):
    n = h.sum()
    c = np.concatenate([[0], np.cumsum(h)]).astype(np.float64) / n
    grid = np.arange(NB + 1) / NB
    return float(np.abs(c - grid).max())


def lift_identities(data):
    """Exact lift identities.  Every r' in S_{K+1} is r or r + 2^K with r in S_K;
    r in S_K \\ L_K keeps both lifts, r in L_K keeps exactly the odd one: r itself if
    x = T^K(r) is odd, r + 2^K if x is even.  Hence for odd l
        sum_{S_{K+1}} e(l r'/2^{K+1}) = sum_{high} e(l r/2^{K+1}) (1 + e(l/2))
                                       + sum_{L_K} e(l r/2^{K+1}) [x odd ? 1 : e(l/2)]
                                     = -sum_{L_K} (-1)^x e(l r/2^{K+1})  = -conj(DK_K(l)),
    and for frequency 2l: e(2l r'/2^{K+1}) = e(l r/2^K) for both lifts, giving
        FD_{K+1}(2l) = 2 FD_K(l) - FDL_K(l).
    Returns the largest normalised residual."""
    worst = 0.0
    for K in sorted(data):
        if K + 1 not in data:
            continue
        A, B = data[K], data[K + 1]
        n = B["N"]
        for l in (1, 3, 5, 7):
            worst = max(worst, abs(B["FD"][l] + A["DK"][l].conjugate()) / n)
        worst = max(worst, abs(B["FD"][2] - (2 * A["FD"][1] - A["FDL"][1])) / n)
        if A["NLOW"] == 0:  # empty class: S_{K+1} = S_K + {0, 2^K}, so M_{K+1}(2l) = 2 M_K(l)
            for l in range(1, LMAX // 2 + 1):
                worst = max(worst, abs(B["FM"][2 * l] - 2 * A["FM"][l]) / n)
        # every r in S_K \ L_K has both lifts, so the upper half of S_{K+1} holds
        # |S_K| - |L_K| plus the x-even part of L_K
        top = int(B["H"][NB // 2 :].sum())
        assert A["N"] - A["NLOW"] <= top <= A["N"], K
    return worst


def main():
    args = sys.argv[1:]
    KB = 22
    if "--brute" in args:
        i = args.index("--brute")
        KB = int(args[i + 1])
        del args[i : i + 2]
    path = Path(args[0]) if args else HERE / "ballot_equidist_data.txt"
    data, meta = parse(path)
    Ks = sorted(data)
    print(f"data: {path.name}  K = {Ks[0]}..{Ks[-1]}  C wall time {meta.get('wall_seconds')} s on NT={meta.get('NT')} threads")

    # 1. brute force
    KB = min(KB, Ks[-1])
    bf = brute(KB, Ks[0])
    worstF = 0.0
    for K in range(Ks[0], KB + 1):
        c, b = data[K], bf[K]
        assert c["N"] == b["N"] and c["NLOW"] == b["NLOW"], K
        assert c["BYA"] == b["BYA"], K
        assert np.array_equal(c["H"], b["H"]) and np.array_equal(c["HL"], b["HL"]), K
        for tag, n in (("FD", c["N"]), ("FDL", c["NLOW"]), ("DK", c["NLOW"]), ("FM", c["N"])):
            for l, v in b[tag].items():
                assert close(c[tag][l], v, n), (K, tag, l, c[tag][l], v)
                worstF = max(worstF, abs(c[tag][l] - v) / max(n, 1))
    print(f"[ok] brute force r < 2^{KB}: N, NLOW, counts by a, H, HL exact for K={Ks[0]}..{KB}; "
          f"FD/FDL/DK/FM(l=1..256) agree to {worstF:.1e} (relative to class size)")
    worstR = 0.0
    for K in range(Ks[0], KB):
        n = bf[K + 1]["N"]
        for l, v in bf[K]["PRED_NEXT"].items():
            worstR = max(worstR, abs(v - bf[K + 1]["FM"][l]) / n, abs(v - data[K + 1]["FM"][l]) / n)
    assert worstR < 1e-9, worstR
    print(f"[ok] recursion M_(K+1)(l) = (1+(-1)^l) sum_S e(lr/2^(K+1)) - sum_L (-1)^(lx) e(lr/2^(K+1)), "
          f"l=1..256, K={Ks[0]}..{KB-1}: max residual/N = {worstR:.1e} (vs brute and vs C)")

    # 2. survival_hist_36
    sp = HERE / "survival_hist_36.txt"
    if sp.exists():
        tot = survival_totals(sp)
        chk = [K for K in Ks if K in tot]
        for K in chk:
            assert tot[K] == data[K]["N"], (K, tot[K], data[K]["N"])
        print(f"[ok] |S_K| equals the survival_hist_36.txt totals for K={chk[0]}..{chk[-1]}")
    else:
        print("[skip] survival_hist_36.txt not found")

    # 3. FD vs FM
    wchk = 0.0
    for K in Ks:
        d = data[K]
        for l, v in d["FD"].items():
            wchk = max(wchk, abs(v - d["FM"][l]) / d["N"])
        assert sum(d["BYA"].values()) == d["N"] == int(d["H"].sum())
        assert d["NLOW"] == int(d["HL"].sum())
    assert wchk < 1e-12, wchk
    print(f"[ok] moment-derived FM vs direct FD at l=1,2,3,5,7,11,101,255: max |diff|/N = {wchk:.1e} over all K")

    # 4. lift identities
    w = lift_identities(data)
    assert w < 1e-12, w
    print(f"[ok] lift identities FD_(K+1)(l odd) = -conj(DK_K(l)), FD_(K+1)(2) = 2FD_K(1) - FDL_K(1): max residual/N = {w:.1e}")
    print()

    # tables
    rows = []
    print("Table 1. S_K.  mm = max_{l<=256} |mu_K(l)| (argmax l), chi2/dof at scale 2^-j, Dst = star discrepancy on the 2^-14 grid")
    print(f"{'K':>3} {'|S_K|':>13} {'mm':>10} {'l*':>4} {'mm*sqrtN':>8} {'chi2 j=1':>9} {'j=4':>6} {'j=8':>6} {'j=12':>6} {'Dst*sqrtN':>9}")
    for K in Ks:
        d = data[K]
        N = d["N"]
        mags = {l: abs(v) / N for l, v in d["FM"].items()}
        lstar = max(mags, key=mags.get)
        mm = mags[lstar]
        c = [chi2(d["H"], j) for j in (1, 4, 8, 12)]
        ds = star_disc(d["H"])
        rows.append((K, N, mm, lstar, c, ds))
        print(f"{K:>3} {N:>13} {mm:>10.3e} {lstar:>4} {mm*math.sqrt(N):>8.3f} {c[0]:>9.3f} {c[1]:>6.2f} {c[2]:>6.2f} {c[3]:>6.2f} {ds*math.sqrt(N):>9.3f}")
    print()

    print("Table 2. Lowest margin class L_K (3^a < 2^{K+1}).  |D_K(l)| sqrt|L_K| for l = 1,3,5,7;  mmL = max over the 8 stored l of |FDL|/|L_K|")
    print(f"{'K':>3} {'|L_K|':>12} {'|L|/|S|':>7} {'D1':>7} {'D3':>7} {'D5':>7} {'D7':>7} {'mmL*sqrtL':>9} {'chi2L j=1':>9} {'j=4':>6} {'j=8':>6} {'DstL*sqrtL':>10}")
    for K in Ks:
        d = data[K]
        nl = d["NLOW"]
        if nl == 0:
            print(f"{K:>3} {0:>12}   (class empty: 3^amin(K) > 2^(K+1))")
            continue
        sq = math.sqrt(nl)
        Dz = [abs(d["DK"][l]) / nl * sq for l in (1, 3, 5, 7)]
        mmL = max(abs(v) for v in d["FDL"].values()) / nl
        cL = [chi2(d["HL"], j) for j in (1, 4, 8)]
        dsL = star_disc(d["HL"])
        print(f"{K:>3} {nl:>12} {nl/d['N']:>7.4f} " + " ".join(f"{z:>7.3f}" for z in Dz)
              + f" {mmL*sq:>9.3f} {cL[0]:>9.3f} {cL[1]:>6.2f} {cL[2]:>6.2f} {dsL*sq:>10.3f}")
    print()

    # fits
    Kf = [K for K in Ks if K >= 20]
    lN = np.log2([data[K]["N"] for K in Kf])
    lmm = np.log2([r[2] for r in rows if r[0] >= 20])
    sN = np.polyfit(Kf, lN, 1)[0]
    smm = np.polyfit(Kf, lmm, 1)[0]
    zsq = np.array([r[2] * math.sqrt(r[1]) for r in rows if r[0] >= 20])
    szs = np.polyfit(Kf, np.log2(zsq), 1)[0]
    print(f"Fit over K={Kf[0]}..{Kf[-1]}: log2|S_K| slope {sN:.4f};  log2 max|mu| slope {smm:.4f} -> rho = {2**smm:.4f};"
          f"  square-root prediction rho = 2^(-{sN/2:.4f}) = {2**(-sN/2):.4f}")
    print(f"  log2(max|mu| sqrt|S_K|) slope {szs:+.4f} per K; mean {zsq.mean():.3f}, min {zsq.min():.3f}, max {zsq.max():.3f}"
          f"  (random-set reference: max of 256 Rayleigh ~ sqrt(ln 256 + 0.58) = {math.sqrt(math.log(256)+0.5772):.2f})")

    # persistence of biases
    print()
    print("Persistence checks over K >= 20 (z-scores; independent N(0,1) across K would give mean ~ +-1/sqrt(#K)):")
    m = len(Kf)
    for j in (1, 2, 4):
        Z = []
        for K in Kf:
            h = data[K]["H"].reshape(1 << j, -1).sum(axis=1).astype(float)
            e = h.sum() / (1 << j)
            Z.append((h - e) / math.sqrt(e))
        Z = np.array(Z)
        mz = Z.mean(axis=0)
        same = [(int((Z[:, b] > 0).sum())) for b in range(1 << j)]
        bmax = int(np.abs(mz).argmax())
        print(f"  scale j={j}: bin z-score mean over K: max |mean| = {abs(mz[bmax]):.2f} at bin {bmax};"
              f" positive-sign counts per bin (of {m}): {same if j <= 2 else 'max ' + str(max(same)) + ', min ' + str(min(same))}")
    for l in (1, 2, 3, 5, 7, 11, 101, 255):
        z = np.array([data[K]["FD"][l] / math.sqrt(data[K]["N"]) for K in Kf])
        nz = np.abs(z) > 1e-9
        print(f"  l={l:>3}: mean of sqrt(N) mu_K(l) = {z.mean().real:+.3f}{z.mean().imag:+.3f}i;"
              f"  Re>0 in {int((z.real[nz] > 0).sum())}/{int(nz.sum())} nonzero K;  exactly zero at {m - int(nz.sum())} K")
    Ds = {l: np.array([data[K]["DK"][l] / math.sqrt(data[K]["NLOW"]) for K in Kf if data[K]["NLOW"]]) for l in (1, 3, 5, 7)}
    for l, z in Ds.items():
        print(f"  D_K({l}) sqrt|L_K|: mean {z.mean().real:+.3f}{z.mean().imag:+.3f}i, mean |.| {np.abs(z).mean():.3f}, Re>0 in {(z.real > 0).sum()}/{len(z)}")
    # sign of the top-bit imbalance
    tb = np.array([(int(data[K]["H"][NB // 2:].sum()) - int(data[K]["H"][: NB // 2].sum())) / math.sqrt(data[K]["N"]) for K in Kf])
    print(f"  top-bit imbalance (upper - lower)/sqrt(N): mean {tb.mean():+.3f}, positive in {(tb > 0).sum()}/{len(tb)}, range [{tb.min():+.2f}, {tb.max():+.2f}]")


if __name__ == "__main__":
    main()
