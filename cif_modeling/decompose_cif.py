#!/usr/bin/env python3

import argparse
import os
import sys
import time


def limit_threads(default="10"):
    n = None
    for i, a in enumerate(sys.argv):
        if a == "--threads" and i + 1 < len(sys.argv):
            n = sys.argv[i + 1]
        elif a.startswith("--threads="):
            n = a.split("=", 1)[1]
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        if n is not None:
            os.environ[v] = n
        else:
            os.environ.setdefault(v, default)


limit_threads()

import numpy as np 

bases = "ACGT"
lags = (-2, -1, 1)
max_mismatch = 10
chastity_grid = [round(x, 2) for x in np.arange(0.50, 0.96, 0.05)] + [0.99]
mix_rounds = 4
mix_subset = 100000
bg_cell = 32.0
refine_rounds = 6
subset = 100000
seed = 1

_t0 = time.time()


def log(msg):
    print(f"[{time.time() - _t0:8.1f}s] {msg}", flush=True)


def prefix(out, tile):
    return os.path.join(out, f"T{tile}_simul")


def cif_path(root, lane, tile, cyc):
    return os.path.join(root, f"L00{lane}", f"C{cyc}.1", f"s_{lane}_{tile}.cif")


def locs_path(root, lane, tile):
    return os.path.join(root, f"L00{lane}", f"s_{lane}_{tile}.locs")


def read_cif(path):
    with open(path, "rb") as f:
        raw = f.read()
    if raw[:3] != b"CIF":
        raise ValueError(f"{path}: not a CIF file")
    nc, n = int.from_bytes(raw[7:9], "little"), int.from_bytes(raw[9:13], "little")
    if nc != 1:
        raise ValueError(f"{path}: expected one cycle per file, got {nc}")
    dt = {1: "<i1", 2: "<i2", 4: "<i4"}[raw[4]]
    return raw[:13], np.frombuffer(raw, dtype=dt, count=4 * n, offset=13).reshape(4, n)


def load_tile(root, lane, tile, nc, dtype=np.int16):
    first = read_cif(cif_path(root, lane, tile, 1))[1]
    y = np.empty((nc, 4, first.shape[1]), dtype=first.dtype if dtype is None else dtype)
    y[0] = first
    for t in range(1, nc):
        y[t] = read_cif(cif_path(root, lane, tile, t + 1))[1]
    return y


def read_locs(path):
    with open(path, "rb") as f:
        raw = f.read()
    n = int(np.frombuffer(raw, dtype="<i4", count=1, offset=8)[0])
    return np.frombuffer(raw, dtype="<f4", count=2 * n, offset=12).reshape(n, 2).astype(np.float64)


def read_matrix(path):
    v = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith(("#", ">")):
                v.extend(float(x) for x in line.split())
    if len(v) < 16:
        raise ValueError(f"{path}: expected 16 values, got {len(v)}")
    return np.array(v[:16], dtype=np.float64).reshape(4, 4)


def read_phasing(path):
    with open(path) as f:
        tok = f.read().split()
    return float(tok[0]), float(tok[1])


def read_oligos(path):
    with open(path) as f:
        return [s for s in (line.strip() for line in f) if s and not s.startswith(">")]


def read_clmap(path):
    cl, ol = [], []
    with open(path) as f:
        for line in f:
            p = [x for x in line.replace("\t", ",").replace(" ", ",").split(",") if x.strip()]
            if len(p) < 2:
                continue
            try:
                c, o = int(float(p[0])), int(float(p[1]))
            except ValueError:
                continue
            cl.append(c)
            ol.append(o)
    return np.array(cl, dtype=np.int64), np.array(ol, dtype=np.int64)


def oligo_codes(olig, nc):
    lut = np.full(256, 255, dtype=np.uint8)
    for k, b in enumerate(bases):
        lut[ord(b)] = k
    o = np.full((len(olig), nc), 255, dtype=np.uint8)
    for j, s in enumerate(olig):
        v = lut[np.frombuffer(s[:nc].encode(), dtype=np.uint8)]
        o[j, :len(v)] = v
    return o


def numbering(cl, ol, calls, oc, n, rng):
    samp = rng.choice(len(cl), size=min(20000, len(cl)), replace=False)
    best = None
    for cb in (0, 1):
        for ob in (0, 1):
            ci, oi = cl[samp] - cb, ol[samp] - ob
            ok = (ci >= 0) & (ci < n) & (oi >= 0) & (oi < len(oc))
            if ok.sum():
                med = float(np.median(np.sum(calls[ci[ok]] != oc[oi[ok]], axis=1)))
                if best is None or med < best[0]:
                    best = (med, cb, ob)
    if best is None:
        raise SystemExit("cluster-oligo table: no row falls inside the cluster / oligo ranges")
    return best[1], best[2]


def template(clmap, oligos, calls, chast, rng):
    n, nc = calls.shape
    olig = read_oligos(oligos)
    oc = oligo_codes(olig, nc)
    cl, ol = read_clmap(clmap)
    cb, ob = numbering(cl, ol, calls, oc, n, rng)
    ci, oi = cl - cb, ol - ob
    ok = (ci >= 0) & (ci < n) & (oi >= 0) & (oi < len(olig))
    oligo_of = np.full(n, -1, dtype=np.int32)
    oligo_of[ci[ok]] = oi[ok]
    tmpl = calls.copy()
    src = np.full(n, -1, dtype=np.int8)
    mapped = np.where(oligo_of >= 0)[0]
    kept = {th: np.zeros(nc, dtype=np.int64) for th in chastity_grid}
    n_used = 0
    step = 200000
    for st in range(0, len(mapped), step):
        idx = mapped[st:st + step]
        oi = oc[oligo_of[idx]]
        use = np.sum((calls[idx] != oi) & (oi != 255), axis=1) <= max_mismatch
        src[idx] = np.where(use, 1, 0)
        sel = idx[use]
        os_ = oc[oligo_of[sel]]
        tmpl[sel] = np.where(os_ != 255, os_, calls[sel])
        mis = (calls[sel] != os_) & (os_ != 255)
        ch = chast[sel].astype(np.float32)
        for th in chastity_grid:
            kept[th] += (mis & (ch >= th)).sum(axis=0)
        n_used += len(sel)
    thr = -1
    if n_used:
        w = min(20, nc // 4)

        def rel_flat(th):
            v = kept[th] / n_used
            lo, hi = v[:w].mean(), v[nc - 1 - w:nc - 1].mean()
            m = (lo + hi) / 2
            return abs(hi - lo) / m if m > 0 else np.inf

        thr = min(chastity_grid, key=rel_flat)
    sel = np.where(src == 1)[0]
    for st in range(0, len(sel), step):
        s = sel[st:st + step]
        keep = (calls[s] != tmpl[s]) & (chast[s].astype(np.float32) >= thr)
        tmpl[s] = np.where(keep, calls[s], tmpl[s])
    log(f"template: {len(mapped)} clusters mapped, oligo used for {n_used} ({n_used / n * 100:.1f}%); "
        f"call kept where chastity >= {thr}")
    return tmpl, src, oligo_of


def phasing_var(ps, qs, extra=2):
    nc = len(ps)
    nj = nc + extra + 2
    pi = np.zeros(nj + 1)
    pi[0] = 1.0
    pm = np.zeros((nj, nc))
    for t in range(nc):
        new = ps[t] * pi
        new[1:] += (1 - ps[t] - qs[t]) * pi[:-1]
        new[2:] += qs[t] * pi[:-2]
        pi = new
        pm[:, t] = pi[1:nj + 1]
    return pm[:nc + extra, :]


def phasing_matrix(nc, p, q, extra=2):
    return phasing_var(np.full(nc, p), np.full(nc, q), extra)


def basecall(y, minv, pinv):
    sx = np.einsum("ntk,tj->njk", y @ minv.T, pinv, optimize=True)
    s = np.argmax(sx, axis=-1).astype(np.uint8)
    s[np.max(sx, axis=-1) <= 0] = 0
    srt = np.sort(np.clip(sx, 0, None), axis=-1)
    m1, m2 = srt[..., 3], srt[..., 2]
    return s, np.where(m1 > 0, m1 / np.maximum(m1 + m2, 1e-9), 0.0).astype(np.float16)


def context_term(s, kc):
    n, nc = s.shape
    out = np.zeros((n, nc, 4), dtype=np.float32)
    tt = np.arange(nc)
    for li, lag in enumerate(lags):
        lo, hi = max(0, -lag), min(nc, nc - lag)
        out[:, lo:hi, :] += kc[tt[lo:hi][None, :], li, s[:, lo:hi], s[:, lo + lag:hi + lag]].astype(np.float32)
    return out


def unit_signal(s, pm, mix, kc=None):
    n, nc = s.shape
    oh = np.zeros((n, nc, 4), dtype=np.float32)
    oh[np.arange(n)[:, None], np.arange(nc)[None, :], s] = 1.0
    c = np.einsum("njk,jt->ntk", oh, pm[:nc, :].astype(np.float32), optimize=True)
    if mix.ndim == 3:
        out = np.einsum("ntk,tck->ntc", c, mix.astype(np.float32), optimize=True)
    else:
        out = c @ mix.T.astype(np.float32)
    if kc is not None:
        out += context_term(s, kc)
    return out


def onblock(s):
    w = np.ones(s.shape + (4,), dtype=np.float32)
    gt = s >= 2
    w[:, :, 0] = w[:, :, 1] = ~gt
    w[:, :, 2] = w[:, :, 3] = gt
    return w


def lam_stats(m, y, s):
    mw = m * onblock(s)
    return np.einsum("ntk,ntk->nt", mw, y), np.einsum("ntk,ntk->nt", mw, m)


def fit_lam_g(a, b, iters=20):
    n, nc = a.shape
    g = np.ones(nc)
    for _ in range(iters):
        lam = (a @ g) / np.maximum(b @ (g * g), 1e-12)
        g = (lam @ a) / np.maximum((lam * lam) @ b, 1e-12)
        lam *= g[0]
        g /= g[0]
    return lam, g


def fit_offset(y, m, w, iters=10):
    n, nc, _ = y.shape
    g = np.ones(nc)
    b = np.zeros((nc, 4), dtype=np.float32)
    mw = m * w
    bb = np.einsum("ntk,ntk->nt", mw, m).astype(np.float64)
    for _ in range(iters):
        a = np.einsum("ntk,ntk->nt", mw, y - b).astype(np.float64)
        for _ in range(5):
            lam = (a @ g) / np.maximum(bb @ (g * g), 1e-12)
            g = (lam @ a) / np.maximum((lam * lam) @ bb, 1e-12)
            lam *= g[0]
            g /= g[0]
        sig = (lam[:, None, None] * g[None, :, None]).astype(np.float32) * m
        b = np.median(y - sig, axis=0).astype(np.float32)
    r = y - sig - b
    return lam, g, b, float(np.sum(r.astype(np.float64) ** 2))


def context_fit(r, s, lam):
    n, nc, _ = r.shape
    out = np.zeros((nc, 3, 4, 4, 4))
    pairs = [(a, b) for a in range(4) for b in range(4) if a != b]
    lam = lam.astype(np.float64)
    for t in range(nc):
        cols, keys = [], []
        for li, lag in enumerate(lags):
            if not 0 <= t + lag < nc:
                continue
            for a, b in pairs:
                ind = (s[:, t] == a) & (s[:, t + lag] == b)
                if ind.sum() >= 50:
                    cols.append(lam * ind)
                    keys.append((li, a, b))
        coef, *_ = np.linalg.lstsq(np.column_stack(cols + [np.ones(n)]), r[:, t, :].astype(np.float64), rcond=None)
        for j, (li, a, b) in enumerate(keys):
            out[t, li, a, b] = coef[j]
    return out


def refit_pq(y, s, w, mix, kc, p, q, nc):
    cache = {}

    def sse(pp, qq):
        key = (round(pp, 9), round(qq, 9))
        if key not in cache:
            cache[key] = fit_offset(y, unit_signal(s, phasing_matrix(nc, pp, qq), mix, kc), w, iters=4)[3]
        return cache[key]

    pp, qq = max(p, 1e-5), max(q, 1e-5)
    for span in ([0.5, 0.7, 0.85, 1.0, 1.2, 1.4, 2.0], [0.9, 0.95, 1.0, 1.05, 1.1]):
        pp = min((pp * f for f in span), key=lambda v: sse(v, qq))
        qq = min((qq * f for f in span), key=lambda v: sse(pp, v))
    return pp, qq


def fit_signal(y, s, mat, p, q):
    nc = y.shape[1]
    w = onblock(s)
    mix = np.repeat(mat[None, :, :], nc, axis=0).astype(np.float64)
    kc = np.zeros((nc, 3, 4, 4, 4))
    pm = phasing_matrix(nc, p, q)
    ps, qs = p, q
    for rnd in range(mix_rounds + 1):
        m = unit_signal(s, pm, mix, kc if rnd else None)
        lam, g, b, sse = fit_offset(y, m, w)
        r = y - (lam[:, None, None] * g[None, :, None]).astype(np.float32) * m
        mix *= g[:, None, None]
        kc *= g[:, None, None, None, None]
        log(f"signal model round {rnd}: sse {sse:.4e}")
        if rnd == mix_rounds:
            break
        kc += context_fit(r - b, s, lam)
        c = unit_signal(s, pm, np.eye(4))
        yk = y - lam[:, None, None].astype(np.float32) * context_term(s, kc)
        good = lam > 0.1 * np.median(lam)
        for t in range(nc):
            z = np.column_stack([lam[good, None] * c[good, t, :], np.ones(good.sum())])
            coef, *_ = np.linalg.lstsq(z, yk[good, t, :].astype(np.float64), rcond=None)
            mix[t] = coef[:4].T
        if rnd < 2:
            ps, qs = refit_pq(y, s, w, mix, kc, ps, qs, nc)
            pm = phasing_matrix(nc, ps, qs)
            log(f"  signal-model phasing p={ps:.6f} q={qs:.6f} (DeCoBase p={p:.6f} q={q:.6f})")
    return mix, kc, ps, qs


def grid_cells(xy, cell):
    ix = np.floor((xy[:, 0] - xy[:, 0].min()) / cell).astype(np.int64)
    iy = np.floor((xy[:, 1] - xy[:, 1].min()) / cell).astype(np.int64)
    cells = iy * (int(ix.max()) + 1) + ix
    return cells, int(cells.max()) + 1


def cell_sums(cells, ncell, r):
    n, nc, k = r.shape
    flat = r.reshape(n, nc * k)
    out = np.empty((ncell, nc * k))
    for j in range(nc * k):
        out[:, j] = np.bincount(cells, weights=flat[:, j], minlength=ncell)
    return out.reshape(ncell, nc, k)


def robust_cov(e):
    mu = np.median(e, axis=0)
    sc = 1.4826 * np.median(np.abs(e - mu), axis=0) + 1e-6
    return np.cov(np.clip(e, mu - 5 * sc, mu + 5 * sc).T)


def noise_by_base(e, s):
    nc = s.shape[1]
    sig = np.full((nc, 4, 4, 4), np.nan)
    for t in range(nc):
        for k in range(4):
            sel = s[:, t] == k
            if sel.sum() >= 100:
                sig[t, k] = robust_cov(e[sel, t])
    return sig


def decompose(a):
    rng = np.random.default_rng(seed)
    nc = a.cycles
    mat = read_matrix(a.matrix)
    p, q = read_phasing(a.phasing)
    xy = read_locs(locs_path(a.root, a.lane, a.tile))
    yall = load_tile(a.root, a.lane, a.tile, nc, dtype=None)
    n = yall.shape[2]
    log(f"tile {a.tile}: n={n} clusters, {nc} cycles, p={p}, q={q}")
    chunks = [np.arange(st, min(st + a.chunk, n)) for st in range(0, n, a.chunk)]

    def ychunk(idx):
        return np.ascontiguousarray(yall[:, :, idx].transpose(2, 0, 1), dtype=np.float32)

    rng.choice(n, size=min(20000, n), replace=False)
    minv, pinv = np.linalg.inv(mat), np.linalg.inv(phasing_matrix(nc, p, q)[:nc, :])
    calls = np.empty((n, nc), dtype=np.uint8)
    chast = np.empty((n, nc), dtype=np.float16)
    for idx in chunks:
        calls[idx], chast[idx] = basecall(ychunk(idx), minv, pinv)
    seqs, src, oligo_of = template(a.cluster_oligo, a.oligos, calls, chast, rng)
    del calls, chast

    midx = np.sort(rng.choice(n, size=min(mix_subset, n), replace=False))
    mix, kc, ps, qs = fit_signal(ychunk(midx), seqs[midx], mat, p, q)
    pm = phasing_matrix(nc, ps, qs)

    def signal(idx):
        return unit_signal(seqs[idx], pm, mix, kc)

    sa = np.empty((n, nc), dtype=np.float32)
    sb = np.empty((n, nc), dtype=np.float32)
    for idx in chunks:
        sa[idx], sb[idx] = lam_stats(signal(idx), ychunk(idx), seqs[idx])
    lam, g = fit_lam_g(sa.astype(np.float64), sb)
    del sa

    cells, ncell = grid_cells(xy, bg_cell)
    sub = np.sort(rng.choice(n, size=min(subset, n), replace=False))

    def residual(idx):
        return ychunk(idx) - (lam[idx][:, None, None] * g[None, :, None]).astype(np.float32) * signal(idx)

    r = residual(sub)
    med = np.median(r, axis=0)
    mad = 1.4826 * np.median(np.abs(r - med), axis=0) + 1e-6
    lo, hi = (med - 5 * mad).astype(np.float32), (med + 5 * mad).astype(np.float32)

    def background(skip=None):
        tot, cnt = np.zeros((ncell, nc, 4)), np.zeros(ncell)
        for idx in chunks:
            if skip is not None:
                idx = idx[~skip[idx]]
                if len(idx) == 0:
                    continue
            tot += cell_sums(cells[idx], ncell, np.clip(residual(idx), lo, hi))
            cnt += np.bincount(cells[idx], minlength=ncell)
        return (tot / np.maximum(cnt, 1)[:, None, None]).astype(np.float32)

    for it in range(refine_rounds):
        bg = background()
        sa = np.empty((n, nc), dtype=np.float32)
        for idx in chunks:
            sa[idx] = lam_stats(signal(idx), ychunk(idx) - bg[cells[idx]], seqs[idx])[0]
        lam, g = fit_lam_g(sa, sb)
        log(f"refinement {it + 1}: median lam {np.median(lam):.1f}, g_T = {g[-1]:.3f}")
    in_sub = np.zeros(n, dtype=bool)
    in_sub[sub] = True
    bg = background(skip=in_sub)
    sig = noise_by_base(residual(sub) - bg[cells[sub]], seqs[sub])

    out = prefix(a.out, a.tile)
    os.makedirs(a.out, exist_ok=True)
    np.save(out + "_sequences.npy", seqs)
    np.save(out + "_source.npy", src)
    np.save(out + "_oligo.npy", oligo_of)
    np.savez_compressed(out + "_params.npz", lane=a.lane, tile=a.tile, cycles=nc, lam=lam.astype(np.float32),
                        g=g, mat=mat, p0=p, q0=q, p=ps, q=qs, mix=mix, kc=kc, bg=bg,
                        cells=cells.astype(np.int32), sigma=sig)
    log(f"saved {out}_*")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="intensity root (L00<lane>/C<t>.1/s_<lane>_<tile>.cif)")
    ap.add_argument("--lane", type=int, default=1)
    ap.add_argument("--tile", type=int, required=True)
    ap.add_argument("--cycles", type=int, default=151, help="read-1 cycles")
    ap.add_argument("--matrix", required=True, help="DeCoBase crosstalk matrix file of the tile")
    ap.add_argument("--phasing", required=True, help="DeCoBase phasing file of the tile")
    ap.add_argument("--cluster-oligo", required=True, help="CSV of (cluster number, oligo number)")
    ap.add_argument("--oligos", required=True, help="oligo file (one per line)")
    ap.add_argument("--out", default="simulation", help="output folder (default simulation)")
    ap.add_argument("--chunk", type=int, default=50000, help="clusters per chunk")
    ap.add_argument("--threads", type=int, default=10, help="BLAS/OpenMP threads")
    decompose(ap.parse_args())


if __name__ == "__main__":
    main()
