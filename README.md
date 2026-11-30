[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24676798.svg)](https://doi.org/10.5281/zenodo.24676798)

# DeCoBase
"DeCoBase: Real-Time Data Readout in DNA Storage System via Decoding-Coupled Basecalling" was submitted to *Bioinformatics* (August 2026).

## Requirements

- Linux
- A C++17 compiler (GCC 9 or later; tested with GCC 13)

## Dataset

The CIF dataset is available at release [DeCoBase_v1.0](https://github.com/PParkJy/DeCoBase/releases/tag/DeCoBase-v1.0).   
It contains cycle-wise intensity data corresponding to the R1 - i7 index - R2 reads (308 cycles) from an Illumina MiSeq v3 paired-end sequencing run.

Download the dataset and place it under an `L001` directory, so that the cycle folders sit directly beneath it:

```
<INTENSITY_ROOT>/
└── L001/
    ├── C1.1/
    │   ├── s_1_1101.cif
    │   ├── s_1_1102.cif
    │   └── ...
    ├── C2.1/
    └── ...
```

`INTENSITY_ROOT` in `params.cfg` is the directory that **contains** `L001`. Each CIF file is read as `<INTENSITY_ROOT>/L00<lane>/C<cycle>.1/s_<lane>_<tile>.cif`.

The LDPC parity-check matrix, the true message bits, and the oligo index tables are given by `PCHK_PATH`, `MESSAGE_PATH`, `INDEX_PATH` and `INDEX_PUNC_PATH`.

## Build

```
make
```

or

```
g++ -std=c++17 -O2 -pthread -o decobase *.cpp -lm
```

`-pthread` is required with glibc older than 2.34.

## Run

```
./decobase -params=../input/params.cfg -flags=../input/flags.cfg -tile-config=../input/tiles.cfg -nc=151 -rsn=435000 -seed=1004
```

| Option | Meaning | Default |
|---|---|---|
| `-params=<path>` | Path to the parameter file | required |
| `-flags=<path>` | Path to the feature-flag file | required |
| `-tile-config=<path>` | Path to the tile list | required |
| `-nc=<int>` | Number of R1 sequencing cycles to process | 151 |
| `-rsn=<int>` | Number of reads to sample over all tiles | 430000 |
| `-seed=<int>` | Random seed used for read sampling | 1004 |
| `-h`, `--help` | Print usage and all parameter keys | |

The run stops with an error message if a required option or a required path in `params.cfg` is missing.

## Configuration files

Example `params.cfg` and `flags.cfg` files are in `input/`. They assume that the config files and the dataset files (parity-check matrix, messages, index files) are all in `../input`.

### params.cfg

One `KEY=VALUE` per line. Lines starting with `#` are ignored. Keys that are not set keep the defaults below.

| Group | Keys (default) |
|---|---|
| Input / output paths (required) | `INTENSITY_ROOT`, `PCHK_PATH`, `MESSAGE_PATH`, `INDEX_PATH`, `INDEX_PUNC_PATH`, `OUTPUT_PREFIX` |
| Output tag | `SAVESUFFIX` (empty) |
| LDPC code / dataset | `INDEX_N` (32), `INDEX_K` (17), `N_PUNCTURING` (1249), `RANK` (10107), `N_SHORTENING` (479), `NUM_OLIGO` (72000), `MAX_ITER` (100) |
| HMM | `HMM_TRANS_PROB` (0.03), `HMM_GAP_OPEN` (-3.0), `HMM_GAP_EXTEND` (-0.5), `ALIGN_MAX_LEN` (15) |
| Decoding-aided dephasing correction | `PHASE1_WINDOW` (6), `PHASE1_THRESHOLD` (5.0), `PHASE2_WINDOW` (6), `PHASE2_RATIO1` (0.75), `PHASE2_RATIO2` (0.8), `EARLY_MARGIN` (10), `EXTENT_NUM` (1), `DECISION_CYCLE` (6) |
| Clustering | `SMALL_CLUSTER_SIZE` (5), `EDIT_DIST_THRESHOLD` (1), `EDIT_PERIOD` (20) |
| Pruning | `TARGET_CLUSTER_SIZE` (5), `PRUNING_PERIOD` (20) |
| Chastity filtering | `CHASTITY_PURE_BASES` (16) |
| LLR | `ERR_PROB` (0.04) |
| Index read and R2 | `R2_ENABLE` (0), `I7_INDEX_CYCLES` (6), `R2_CYCLES` (151), `OLIGO_LEN` (152), `I7_EXPECTED` (ATCACG) |

### flags.cfg

Feature switches. Accepted values are `1` / `true` / `on` and `0` / `false` / `off`.

| Key | Default | Effect |
|---|---|---|
| `USE_MATRIX_CORRECTION` | on | Apply the crosstalk matrix correction |
| `USE_PHASING_CORRECTION` | on | Apply the phasing / prephasing correction |
| `USE_INDEL_CORRECTION` | on | Enable decoding-aided dephasing correction |
| `USE_EDIT_CLUSTERING` | on | Enable edit/Hamming-distance re-clustering |
| `USE_RELIABILITY_PRUNING` | on | Drop low-reliability reads from large clusters periodically |
| `USE_FILTERED_LLR` | on | Exclude reads under tracking from the LLR of small clusters |
| `USE_REDECODE` | off | Retry decoding for failed streams |
| `USE_CHASTITY_FILTER` | off | Apply the chastity filter to the index cycles |
| `USE_HIGH_ERROR_RETIRE` | on | Remove reads whose error type is not decided within the extension limit |
| `USE_TRACK_RELIABILITY_LLR` | off | Decode again with the LLR of clean reads (no mismatch in the last 20 positions) scaled by 1.3 |

### tiles.cfg

One line per tile:

```
lane,tile,matrix_path,phasing_path
```

`matrix_path` and `phasing_path` are optional. Omit them, leave them blank, or write `auto` to have DeCoBase estimate the crosstalk matrix and the phasing / prephasing rates from the data itself. All three forms below are equivalent:

```
1,1101,auto,auto
1,1101,,
1,1101
```

The two paths are independent, so you may supply one and estimate the other:

```
1,1101,estimated/s_1_1_1101_matrix.txt,auto
```

Lines starting with `#` are ignored.

### Pre-estimated crosstalk and phasing values

The `estimated/` directory contains crosstalk matrices and phasing rates that DeCoBase estimated from the Illumina MiSeq v3 run described above, for all 38 tiles (1101–1119, 2101–2119).

```
estimated/
├── s_1_1_1101_matrix.txt
├── s_1_1_1101_phasing.txt
├── s_1_1_1102_matrix.txt
└── ...
```

To reuse them, point `tiles.cfg` at the files:

```
1,1101,estimated/s_1_1_1101_matrix.txt,estimated/s_1_1_1101_phasing.txt
1,1102,estimated/s_1_1_1102_matrix.txt,estimated/s_1_1_1102_phasing.txt
```

At startup each tile reports where its values came from:

```
Tile 1_1101: 712000 clusters (offset=0, matrix=file, phasing=ESTIMATE)
```

`file` means the values were loaded from disk; `ESTIMATE` means they are estimated in this run.

File formats, should you wish to supply your own:

- **Matrix** — the 4x4 crosstalk matrix in row-major order (A, C, G, T), one value per line (16 lines). Lines starting with `#` are ignored. Only the first number on each line is read, so the four values of a row cannot share a line.
- **Phasing** — a single line holding the phasing rate and the prephasing rate, separated by whitespace. Comments are not supported in this file.

## Output

Progress messages are printed to the terminal. Two CSV files are written:

```
<OUTPUT_PREFIX>throughput_<SAVESUFFIX>_RSN<rsn>_seed<seed>.csv
<OUTPUT_PREFIX>summary_<SAVESUFFIX>_RSN<rsn>_seed<seed>.csv
```

With `R2_ENABLE=1`, `<OUTPUT_PREFIX>r2_summary_<SAVESUFFIX>_RSN<rsn>_seed<seed>.csv` is also written.

### throughput

One row per decoded cycle:

| Column | Meaning |
|---|---|
| `cycle` | Cycle index (1-based) |
| `elapsed_sec` | CPU time elapsed since the start of the run |
| `zero_ber_stream_count` | Number of data frames recovered without bit errors up to this cycle |
| `throughput_stream_per_sec` | Recovered frames per CPU second |
| `bit_err_cnt1`, `bit_err_cnt2` | Residual bit-error counts for the two decoded messages of this cycle |
| `elapsed_wall_sec` | Wall-clock time elapsed since the start of the run |
| `frames_ok` | Number of frames decoded so far |

`zero_ber_stream_count` is the main result: it shows how many data frames had been fully recovered by each cycle, which is what makes the real-time readout behaviour visible.

### summary

One row per run: the flag settings and key parameters, the number of frames and frames recovered, the cycle and wall-clock time of the first and of full recovery, read counts (sampled, CRC-valid, re-clustered, retired, pruned), correction counts (substitution, deletion, insertion), per-stage times, and total wall / CPU time.

## Contact

E-mail: wldus8677@gmail.com  
Homepage: [CICL](https://cctl.jnu.ac.kr/)
