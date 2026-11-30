# Synthetic MiSeq CIF generation

Scripts that decompose the CIF intensities of real MiSeq tiles into a signal model and generate synthetic
tiles under controlled conditions (phasing, noise, read length). The synthetic tiles have the same layout
as the real run, so the basecaller and decoder read them in place of the real intensities.

| File | Role |
|---|---|
| `cif_decompose.py` | decomposition of one real tile |
| `generate_cif.py` | one synthetic tile from a decomposition |
| `run_tiles_gen.sh` | both steps for every tile and condition |

## Requirements

- Python 3.9 or later (tested with 3.13)
- NumPy 1.20 or later (tested with 2.5.3)
- Optional: [rapidfuzz](https://pypi.org/project/rapidfuzz/) for shortened runs (`--shorten-to`).
  Without it, reads with indels are not re-aligned to their oligo, and a warning is printed.
- bash 4.3 or later for `run_tiles_gen.sh`

```bash
pip install numpy rapidfuzz
```

## Input

| Input | Description |
|---|---|
| intensity root | real run: `L00<lane>/C<cycle>.1/s_<lane>_<tile>.cif` (one cycle per file) and `L00<lane>/s_<lane>_<tile>.locs` |
| matrix file | crosstalk matrix estimated by DeCoBase for the tile (16 values; rows = channels, columns = bases A, C, G, T) |
| phasing file | phasing and prephasing estimated by DeCoBase for the tile (`<phasing> <prephasing>`) |
| cluster-oligo CSV | one row per mapped cluster: `cluster number, oligo number`. 0- or 1-based numbering is detected automatically |
| oligo file | designed oligos, one per line |

## Model

For cluster *i* and cycle *t* (4-channel vector):

```
y[i,t] = lam_i * g_t * ( a_t c[i,t] + k_t(s_i) )  +  bg[cell(i), t]  +  e[i,t]
```

- `s_i` is the template sequence of the cluster.
  - It is the cluster's oligo when that differs from the basecall in at most 10 positions.
  - At a mismatch, the call is kept when its chastity is above a threshold chosen automatically. This keeps synthesis substitutions in the molecule.
  - Clusters without a reliable oligo keep the call.
- `c[i,t]` is the dye composition of `s_i` after phasing with probabilities `p` and `q`.
- `a_t` is the per-cycle 4×4 mixing matrix; it carries base brightness, crosstalk and their drift.
- `k_t` is the context-dependent leakage of the neighbouring bases (lags −2, −1, +1).
- `lam_i` is the cluster brightness and `g_t` the signal decay.
- `bg` is the background on a 32 px grid.

`cif_decompose.py` estimates all of these from the real tile. `generate_cif.py` then rebuilds the signal with two knobs and adds noise:

- **κ** (`--phasing-scale`) multiplies `p`, `q` and the context leakage.
- **η** (`--noise-scale`) multiplies the noise.
- **The noise is bootstrapped at cluster level.** For each read cycle it takes the cluster's own real residual at a nearby cycle (at most ±10 cycles away) with the same template base, rescaled by the per-cycle noise level. This keeps each cluster's noise level, channel shape and tails.

`--shorten-to L` makes an evenly compressed run that degrades faster:

- **Shorter oligo:** `T − L` positions are removed from the design (`--shorten-range`, default 20:100).
- **Cycle state:** read cycle *k* takes the state of measured cycle `1 + (k−1)(T−1)/(L−1)`, so the L-cycle read ends as degraded as cycle T.
- **Phasing:** each read cycle uses `p' = 1 − (1 − p)^r` with `r = (T−1)/(L−1)`, and likewise for `q`.

## Usage

### One tile

```bash
python3 cif_decompose.py --root RUN --lane 1 --tile {tile} --cycles 151 \
    --matrix estimated/decobase/s_1_1_{tile}_matrix.txt --phasing estimated/decobase/s_1_1_{tile}_phasing.txt \
    --cluster-oligo clmap/clList_{tile}1_final.csv --oligos oligo_R1.txt --out simulation

python3 generate_cif.py --decomp simulation/T{tile}_simul --root RUN --out-root synthetic/T{tile}_x1_L151
python3 generate_cif.py --decomp simulation/T{tile}_simul --root RUN --out-root synthetic/T{tile}_k1.3_L151 --phasing-scale 1.3
python3 generate_cif.py --decomp simulation/T{tile}_simul --root RUN --out-root synthetic/T{tile}_eta1.2_L151 --noise-scale 1.2
python3 generate_cif.py --decomp simulation/T{tile}_simul --root RUN --out-root synthetic/T{tile}_x1fastu_L100 \
    --oligos oligo_R1.txt --shorten-to 100 --shorten-range 20:100
```

### Every tile

```bash
bash run_tiles_gen.sh --root RUN --oligos oligo_R1.txt \
    --matrix 'est/s_{lane}_1_{tile}_matrix.txt' --phasing 'est/s_{lane}_1_{tile}_phasing.txt' \
    --cluster-oligo 'clmap/clList_{tile}1_final.csv' \
    --ngroups 12 --threads 4
```

- **Tiles:** every tile with a matrix file is processed. Use `--tiles` or `--tiles-file` (a `lane,tile` file) to choose them.
- **Restarting:** finished decompositions and conditions are skipped, so a stopped run can be started again with the same command.
- **Progress:** `--list` prints what is left.
- **All options:** `bash run_tiles_gen.sh --help`.

Conditions (`--conds`) are named as follows.

| Name | Options | |
|---|---|---|
| `x1_L151` | none | as measured |
| `k<a>_L151` | `--phasing-scale a` | e.g. `k0.3_L151`, `k1.3_L151` |
| `eta<b>_L151` | `--noise-scale b` | e.g. `eta1.2_L151` |
| `k<a>eta<b>_L151` | both | |
| `x1fastu_L<n>` | `--shorten-to n` | evenly compressed faster-degrading run |

`x1_L100` is not generated: it is `x1_L151` decoded with 100 cycles (`-nc=100`).

The default conditions are `x1_L151 x1fastu_L100 k0.3_L151 k1.3_L151 eta1.2_L151 eta1.3_L151 eta1.5_L151`.

## Output

**Decomposition** (`simulation/T<tile>_simul_*`)

| File | Content |
|---|---|
| `_params.npz` | `lam`, `g`, `mix` (a_t), `kc` (context leakage), `p`, `q` (signal model), `p0`, `q0`, `mat` (DeCoBase), `bg`, `cells` (background grid), `sigma` (residual covariance per cycle and called base) |
| `_sequences.npy` | template `s_i`, uint8 [clusters, cycles] (0 = A, 1 = C, 2 = G, 3 = T) |
| `_source.npy` | template source per cluster: 1 oligo, 0 call (mapped but rejected), −1 unmapped |
| `_oligo.npy` | oligo index per cluster (−1 unmapped) |

**Synthetic tile** (`--out-root`)

- **Intensities:** `L00<lane>/C<cycle>.1/s_<lane>_<tile>.cif` (int16), using the real tile's headers.
- **Other files:** a copy of the locs file. For full-length runs, the real tile's lane-level files and its cycles after read 1 (index, read 2) are symlinked.
- **Truth** (`truth_L<lane>_T<tile>/`): `truth.npy` and `truth.fastq` hold the true sequences (FASTQ ids `@1, @2, …` in locs order). `gen_config.json` records the options, and `column_map.json` records the design positions of shortened runs.

## Reproducibility

The random seeds are fixed, so the same inputs and options give the same files.
