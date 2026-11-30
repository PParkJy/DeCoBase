#!/usr/bin/env python3

import argparse
import json
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cif_decompose import (cif_path, load_tile, locs_path, log, phasing_matrix, 
                           phasing_var, read_oligos, unit_signal)
import numpy as np  

boot_window = 10
boot_tries = 80
seed = 1
shorten_seed = 1
realign_dist = 20


def noise_factors(sig):
    s = sig.copy()
    for k in range(4):
        bad = np.isnan(s[:, k]).any(axis=(1, 2))
        if bad.any():
            s[bad, k] = np.nanmean(s[~bad, k], axis=0)
    f = np.zeros_like(s)
    for t in range(s.shape[0]):
        for k in range(4):
            w, v = np.linalg.eigh((s[t, k] + s[t, k].T) / 2)
            f[t, k] = v * np.sqrt(np.clip(w, 0, None))[None, :]
    return f.astype(np.float32)


    d = dict(np.load(pre + "_params.npz"))
    d = {k: (v.item() if v.ndim == 0 else v) for k, v in d.items()}
    d["seqs"] = np.load(pre + "_sequences.npy").astype(np.uint8)
    d["n"] = d["lam"].shape[0]
    d["lam"] = d["lam"].astype(np.float64)
    d["bg"] = d["bg"].astype(np.float32)
    return d


def write_fastq(path, seqs):
    lut = np.frombuffer(b"ACGT", dtype=np.uint8)
    qual = "I" * seqs.shape[1]
    with open(path, "w") as f:
        for i in range(seqs.shape[0]):
            f.write(f"@{i + 1}\n{lut[seqs[i]].tobytes().decode()}\n+\n{qual}\n")


def removed_positions(nc, length, rng_txt):
    x, y = rng_txt.split(":")
    lo, hi = (1 if x.strip() in ("", "T") else int(x)), (nc if y.strip() in ("", "T") else int(y))
    pool = np.arange(lo, hi + 1)
    if nc - length > len(pool):
        sys.exit(f"cannot remove {nc - length} positions from {lo}..{hi}")
    rm = sorted(np.random.default_rng(shorten_seed).choice(pool, nc - length, replace=False).tolist())
    log(f"shortening to {length} cycles: removed positions " + ",".join(map(str, rm)))
    return rm, [j for j in range(1, nc + 1) if j not in set(rm)]


def realign(c, o, pos, first, nc, n_out, fallback):
    from rapidfuzz.distance import Levenshtein
    best = None
    for kk in range(max(1, nc - 10), min(len(o), nc + 10) + 1):
        dist = Levenshtein.distance(c, o[:kk], score_cutoff=realign_dist)
        if dist <= realign_dist and (best is None or dist < best[0]):
            best = (dist, kk)
    if best is None:
        return None
    ref = o[:best[1]]
    at, ins = {}, {}
    i = j = 0
    for op in list(Levenshtein.editops(ref, c)) + [None]:
        si = len(ref) if op is None else op.src_pos
        sj = len(c) if op is None else op.dest_pos
        while i < si and j < sj:
            at[i] = c[j]
            i += 1
            j += 1
        if op is None:
            break
        if op.tag == "replace":
            at[i] = c[j]
            i += 1
            j += 1
        elif op.tag == "delete":
            i += 1
        else:
            ins.setdefault(i, []).append(c[j])
            j += 1
    tail = [b for kp, bs in ins.items() if kp >= len(ref) for b in bs]
    end = (max(at) + 1) if at else 0
    seq, prev = [], -1
    for k, jp in enumerate(pos.tolist()):
        if first[k]:
            for kp in range(prev + 1, jp + 1):
                seq.extend(ins.get(kp, []))
            prev = max(prev, jp)
            if jp in at:
                seq.append(at[jp])
            elif jp >= end:
                seq.append(o[jp])
        else:
            seq.append(at.get(jp, o[jp]))
    if len(seq) < n_out:
        seq.extend(list(o[max(pos.max() + 1, end):]) + tail)
        if len(seq) < n_out:
            seq.extend(fallback[len(seq):])
    return seq[:n_out]


def remap(truth, pos0, nc, pre, oligos):
    n_out = len(pos0)
    pos = np.asarray(pos0, dtype=np.int64)
    out = np.ascontiguousarray(truth[:, pos])
    try:
        import rapidfuzz  # noqa: F401
    except ImportError:
        log("WARNING: rapidfuzz not available; shifted reads keep the plain column remap")
        return out
    if not oligos:
        log("WARNING: --oligos not given; shifted reads keep the plain column remap")
        return out
    src, oligo_of = np.load(pre + "_source.npy"), np.load(pre + "_oligo.npy")
    olig = read_oligos(oligos)
    lut = np.frombuffer(b"ACGT", dtype=np.uint8)
    code = {c: i for i, c in enumerate("ACGT")}
    seen, first = set(), []
    for jp in pos.tolist():
        first.append(jp not in seen)
        seen.add(jp)
    n_done = n_changed = 0
    for i in np.where((src == 0) & (oligo_of >= 0))[0]:
        seq = realign(lut[truth[i, :nc]].tobytes().decode(), olig[oligo_of[i]], pos, first, nc, n_out,
                      lut[out[i]].tobytes().decode())
        if seq is None:
            continue
        new = np.array([code[x] for x in seq], dtype=np.uint8)
        n_done += 1
        if not np.array_equal(new, out[i]):
            out[i] = new
            n_changed += 1
    log(f"shifted reads re-aligned: {n_changed} changed of {n_done}")
    return out


class bootstrap:
    def __init__(self, d, root, f_out, centre):
        self.d, self.nc, self.centre = d, d["cycles"], centre
        self.y = load_tile(root, d["lane"], d["tile"], self.nc)
        self.seqs = d["seqs"].astype(np.int64)
        self.pm = phasing_matrix(self.nc, d["p"], d["q"])
        self.g = d["g"].astype(np.float32)
        self.sd_src = np.sqrt(np.einsum("tbcc->tbc", np.nan_to_num(d["sigma"]))).astype(np.float32)
        self.sd_out = np.sqrt((f_out.astype(np.float64) ** 2).sum(axis=-1)).astype(np.float32)
        self.rng = np.random.default_rng(seed + 7919)
        self.n_fallback = 0

    def residual(self, idx):
        d = self.d
        m = unit_signal(self.seqs[idx], self.pm, d["mix"], d["kc"])
        return self.y[:, :, idx].transpose(2, 0, 1).astype(np.float32) \
            - d["lam"][idx, None, None].astype(np.float32) * self.g[None, :, None] * m - d["bg"][d["cells"][idx]]

    def sources(self, ss, sb):
        n, nc = sb.shape
        ii = np.broadcast_to(np.arange(n)[:, None], (n, nc))
        ce = np.broadcast_to(self.centre[None, :], (n, nc))
        src = np.full((n, nc), -1, dtype=np.int64)
        for _ in range(boot_tries):
            need = src < 0
            if not need.any():
                break
            c = ce + self.rng.integers(1, boot_window + 1, size=(n, nc)) * self.rng.choice([-1, 1], size=(n, nc))
            ok = need & (c >= 0) & (c < self.nc)
            c2 = np.clip(c, 0, self.nc - 1)
            ok &= ss[ii, c2] == sb
            src[ok] = c2[ok]
        left = src < 0
        if left.any():
            self.n_fallback += int(left.sum())
            o = self.rng.integers(1, boot_window + 1, size=int(left.sum()))
            c = ce[left] - o
            src[left] = np.where(c >= 0, c, ce[left] + o).clip(0, self.nc - 1)
        return src, ii

    def draw(self, idx, s, eta):
        n, nc = s.shape
        ss, sb = self.seqs[idx], s.astype(np.int64)
        e = self.residual(idx)
        src, ii = self.sources(ss, sb)
        tt = np.broadcast_to(np.arange(nc)[None, :], (n, nc))
        return eta * e[ii, src] * (self.sd_out[tt, sb] / np.maximum(self.sd_src[src, ss[ii, src]], 1e-6))


def write_cifs(y, root, out_root, lane, tile, n, nc_meas):
    for t in range(y.shape[0]):
        src = cif_path(root, lane, tile, min(t + 1, nc_meas))
        with open(src, "rb") as f:
            hdr = bytearray(f.read(13))
        if hdr[:3] != b"CIF" or int.from_bytes(hdr[9:13], "little") != n:
            sys.exit(f"{src}: not a CIF file of {n} clusters")
        hdr[4] = 2
        dst = cif_path(out_root, lane, tile, t + 1)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst, "wb") as f:
            f.write(bytes(hdr) + np.ascontiguousarray(y[t]).astype("<i2").tobytes())
    log(f"wrote {y.shape[0]} CIF files under {out_root}")


def link_rest(root, out_root, lane, tile, nc, cycles):
    """Copy the locs file; symlink the real tile's lane-level files and, if cycles, its cycles > nc."""
    shutil.copy2(locs_path(root, lane, tile), locs_path(out_root, lane, tile))
    lane_dir, src_lane, tag = os.path.join(out_root, f"L00{lane}"), os.path.join(root, f"L00{lane}"), f"_{lane}_{tile}."
    for name in sorted(os.listdir(src_lane)):
        sp = os.path.join(src_lane, name)
        if os.path.isdir(sp) and name.startswith("C") and name.endswith(".1"):
            try:
                cyc = int(name[1:-2])
            except ValueError:
                continue
            if cyc <= nc or not cycles:
                continue
            for fn in os.listdir(sp):
                dst = os.path.join(lane_dir, name, fn)
                if tag in fn and not os.path.lexists(dst):
                    os.makedirs(os.path.dirname(dst), exist_ok=True)
                    os.symlink(os.path.abspath(os.path.join(sp, fn)), dst)
        elif os.path.isfile(sp) and tag in name and not name.endswith(".locs"):
            dst = os.path.join(lane_dir, name)
            if not os.path.lexists(dst):
                os.symlink(os.path.abspath(sp), dst)


def write_truth(truth_dir, truth, cfg, cmap):
    os.makedirs(truth_dir, exist_ok=True)
    np.save(os.path.join(truth_dir, "truth.npy"), truth)
    write_fastq(os.path.join(truth_dir, "truth.fastq"), truth)
    if cmap is not None:
        with open(os.path.join(truth_dir, "column_map.json"), "w") as f:
            json.dump(cmap, f, indent=2)
    with open(os.path.join(truth_dir, "gen_config.json"), "w") as f:
        json.dump(cfg, f, indent=2)


def generate(a):
    d = load_decomp(a.decomp)
    lane, tile, nc_meas, n = d["lane"], d["tile"], d["cycles"], d["n"]
    log(f"lane {lane} tile {tile}: n={n}, {nc_meas} cycles; noise x{a.noise_scale}, phasing x{a.phasing_scale}")
    f_noise = noise_factors(d["sigma"])
    truth, nc = d["seqs"], nc_meas
    mix, kc, g, bg = d["mix"], d["kc"], d["g"], d["bg"]
    rm = pos = None
    if a.shorten_to is not None and a.shorten_to < nc_meas:
        rm, pos = removed_positions(nc_meas, a.shorten_to, a.shorten_range)
        truth = remap(truth, [j - 1 for j in pos], nc_meas, a.decomp, a.oligos)
        nc = a.shorten_to
        r = (nc_meas - 1) / (nc - 1)
        ix = np.rint(np.arange(nc) * r).astype(int).clip(0, nc_meas - 1)
        mix, kc, g, f_noise = mix[ix], kc[ix], g[ix], f_noise[ix]
        bg = np.ascontiguousarray(bg[:, ix])
        gap = np.full(nc, r)
        pk, qk = a.phasing_scale * d["p"], a.phasing_scale * d["q"]
        pm = phasing_var(1 - (1 - pk) ** gap, 1 - (1 - qk) ** gap)
        centre = ix
    else:
        pm = phasing_matrix(nc, a.phasing_scale * d["p"], a.phasing_scale * d["q"])
        centre = np.arange(nc)
    kc = a.phasing_scale * kc
    eta = np.float32(1 + (a.noise_scale - 1))
    noise = bootstrap(d, a.root, f_noise, centre)
    lam = d["lam"]
    y = np.empty((nc, 4, n), dtype=np.int16)
    for st in range(0, n, a.chunk):
        idx = np.arange(st, min(n, st + a.chunk))
        s = truth[idx]
        v = lam[idx][:, None, None].astype(np.float32) * g[None, :, None].astype(np.float32) * unit_signal(s, pm, mix, kc)
        v += bg[d["cells"][idx]]
        v += noise.draw(idx, s, eta)
        y[:, :, idx] = np.clip(np.rint(v), -32768, 32767).astype(np.int16).transpose(1, 2, 0)
    log(f"signal generated; {noise.n_fallback} (cluster, cycle) without a same-base source cycle")
    write_cifs(y, a.root, a.out_root, lane, tile, n, nc_meas)
    link_rest(a.root, a.out_root, lane, tile, nc, cycles=pos is None)
    cfg = dict(vars(a), lane=lane, tile=tile, cycles=nc, cycles_measured=nc_meas, removed_positions=rm, n=n,
               p=d["p"], q=d["q"], boot_window=boot_window, seed=seed, shorten_seed=shorten_seed)
    cmap = None if pos is None else {"measured_cycles": nc_meas, "total_cycles": nc,
                                     "positions_1based": pos, "removed_positions_1based": rm}
    write_truth(a.truth_dir or os.path.join(a.out_root, f"truth_L{lane}_T{tile}"), truth, cfg, cmap)
    log("done")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--decomp", required=True, help="path prefix of the decomposition, e.g. simulation/T2117_simul")
    ap.add_argument("--root", required=True, help="real intensity root")
    ap.add_argument("--out-root", required=True, help="synthetic intensity root to write")
    ap.add_argument("--truth-dir", default=None, help="default <out-root>/truth_L<lane>_T<tile>")
    ap.add_argument("--phasing-scale", type=float, default=1.0, help="kappa: p, q and context leakage")
    ap.add_argument("--noise-scale", type=float, default=1.0, help="eta: bootstrapped residual")
    ap.add_argument("--shorten-to", type=int, default=None, help="cycles of an evenly compressed faster-degrading run")
    ap.add_argument("--shorten-range", default="20:100", help="1-based range of the removed positions")
    ap.add_argument("--oligos", default=None, help="oligo file (re-alignment of shifted reads with --shorten-to)")
    ap.add_argument("--chunk", type=int, default=20000, help="clusters per chunk")
    ap.add_argument("--threads", type=int, default=10, help="BLAS/OpenMP threads")
    generate(ap.parse_args())


if __name__ == "__main__":
    main()
