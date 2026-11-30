#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
usage: bash run_tiles_gen.sh --root DIR --oligos FILE --matrix PATTERN --phasing PATTERN --cluster-oligo PATTERN [options]

Decomposes every tile once (cif_decompose.py) and makes one synthetic tile per condition (generate_cif.py).
Finished decompositions and conditions are skipped, so a stopped run can be restarted.
Patterns may contain {lane} and {tile}.

required
  --root DIR               real intensity root (L00<lane>/C<t>.1/s_<lane>_<tile>.cif, locs)
  --oligos FILE            oligo file
  --matrix PATTERN         DeCoBase matrix file, e.g. 'est/s_{lane}_1_{tile}_matrix.txt'
  --phasing PATTERN        DeCoBase phasing file, e.g. 'est/s_{lane}_1_{tile}_phasing.txt'
  --cluster-oligo PATTERN  cluster -> oligo CSV, e.g. 'clmap/clList_{tile}1_final.csv'
options
  --decomp DIR             decompositions: DIR/T<tile>_simul_* (default simulation)
  --out DIR                synthetic tiles: DIR/T<tile>_<condition> (default synthetic)
  --lane N                 (default 1)
  --cycles N               read-1 cycles of the real run (default 151)
  --tiles "T1 T2 ..."      default: every tile with a --matrix file
  --tiles-file FILE        tiles from a 'lane,tile' file
  --exclude "T1 T2 ..."
  --conds "C1 C2 ..."      default: x1_L151 x1fastu_L100 k0.3_L151 k1.3_L151 eta1.2_L151 eta1.3_L151 eta1.5_L151
                             x1_L<cycles>          as measured
                             k<a>_L<cycles>        --phasing-scale a
                             eta<b>_L<cycles>      --noise-scale b
                             k<a>eta<b>_L<cycles>  both
                             x1fastu_L<n>          --shorten-to n
                           (x1_L100 is x1_L151 decoded with -nc=100)
  --first "C1 ..."         conditions made on every tile before the others (default x1_L151; "" = one pass)
  --shorten-range a:b      positions removed for x1fastu_L<n> (default 20:100)
  --threads N              threads per process (default 4)
  --ngroups N              N groups of tiles in parallel; logs <log-dir>/gen_g<k>.log
  --group k/N              only the k-th of N groups
  --log-dir DIR            (default .)
  --list                   print the tiles and what is left
EOF
  exit "${1:-0}"
}
die() { echo "error: $*" >&2; exit 1; }

code=$(cd "$(dirname "$0")" && pwd)
args=("$@")
root= oligos= matrix= phasing= clmap=
decomp=simulation out=synthetic lane=1 cycles=151
tiles= tiles_file= exclude=
conds="x1_L151 x1fastu_L100 k0.3_L151 k1.3_L151 eta1.2_L151 eta1.3_L151 eta1.5_L151"
first="x1_L151" shorten_range="20:100" threads=4
ngroups= group= log_dir=. list=
while [ $# -gt 0 ]; do
  case $1 in
    --root) root=$2 ;;             --oligos) oligos=$2 ;;
    --matrix) matrix=$2 ;;         --phasing) phasing=$2 ;;
    --cluster-oligo) clmap=$2 ;;   --decomp) decomp=$2 ;;
    --out) out=$2 ;;               --lane) lane=$2 ;;
    --cycles) cycles=$2 ;;         --tiles) tiles=$2 ;;
    --tiles-file) tiles_file=$2 ;; --exclude) exclude=$2 ;;
    --conds) conds=$2 ;;           --first) first=$2 ;;
    --shorten-range) shorten_range=$2 ;;
    --threads) threads=$2 ;;       --ngroups) ngroups=$2 ;;
    --group) group=$2 ;;           --log-dir) log_dir=$2 ;;
    --list) list=1; shift; continue ;;
    -h|--help) usage ;;
    *) echo "unknown option $1" >&2; usage 1 ;;
  esac
  [ $# -ge 2 ] || die "$1 needs a value"
  shift 2
done
for v in root:root oligos:oligos matrix:matrix phasing:phasing cluster-oligo:clmap; do
  var=${v#*:}; [ -n "${!var}" ] || die "missing --${v%%:*}"
done

fill() { local s=${1//\{lane\}/$lane}; echo "${s//\{tile\}/$2}"; }

opts_of() {
  local c=$1
  if [[ $c =~ ^x1_L([0-9]+)$ ]]; then
    [ "${BASH_REMATCH[1]}" = "$cycles" ] || { echo "$c: not generated; decode x1_L$cycles with -nc=${BASH_REMATCH[1]}" >&2; return 1; }
    echo ""
  elif [[ $c =~ ^x1fastu_L([0-9]+)$ ]]; then
    echo "--shorten-to ${BASH_REMATCH[1]} --shorten-range $shorten_range"
  elif [[ $c =~ ^k([0-9.]+)eta([0-9.]+)_L$cycles$ ]]; then
    echo "--phasing-scale ${BASH_REMATCH[1]} --noise-scale ${BASH_REMATCH[2]}"
  elif [[ $c =~ ^k([0-9.]+)_L$cycles$ ]]; then
    echo "--phasing-scale ${BASH_REMATCH[1]}"
  elif [[ $c =~ ^eta([0-9.]+)_L$cycles$ ]]; then
    echo "--noise-scale ${BASH_REMATCH[1]}"
  else
    echo "unknown condition $c" >&2; return 1
  fi
}
for c in $conds; do opts_of "$c" > /dev/null || exit 1; done
done_cond() { [ -f "$out/T$1_$2/truth_L${lane}_T$1/truth.npy" ]; }

if [ -z "$tiles" ] && [ -n "$tiles_file" ]; then
  tiles=$(tr -d '\r' < "$tiles_file" | awk -F, -v l=$lane '$1+0 == l && $2 ~ /^ *[0-9]+ *$/ {print $2+0}' | tr '\n' ' ')
elif [ -z "$tiles" ]; then
  pat=${matrix//\{lane\}/$lane}
  pre=${pat%%\{tile\}*}; post=${pat#*\{tile\}}
  tiles=$(for f in ${pat//\{tile\}/*}; do t=${f#"$pre"}; t=${t%"$post"}; if [[ $t =~ ^[0-9]+$ ]]; then echo $t; fi; done \
          | sort -n | tr '\n' ' ')
fi
tiles=$(for t in $tiles; do [[ " $exclude " == *" $t "* ]] || echo $t; done | tr '\n' ' ')
[ -n "${tiles// }" ] || die "no tiles"

if [ -n "$ngroups" ] && [ -z "$group" ]; then
  mkdir -p "$log_dir"
  echo "$(echo $tiles | wc -w) tiles in $ngroups groups x $threads threads -> $out; logs $log_dir/gen_g*.log"
  pids=()
  for k in $(seq 1 $ngroups); do
    bash "$0" "${args[@]}" --tiles "$tiles" --exclude "" --group $k/$ngroups > "$log_dir/gen_g$k.log" 2>&1 &
    pids+=($!)
    echo "  group $k: pid ${pids[-1]}"
  done
  trap 'echo "stopping groups"; kill ${pids[*]} 2>/dev/null; pkill -P $$ 2>/dev/null; exit 1' INT TERM
  fail=0
  for p in "${pids[@]}"; do wait $p || fail=1; done
  echo "all groups finished$([ $fail = 1 ] && echo " (some failed: see $log_dir/gen_g*.log)")"
  exit $fail
fi
if [ -n "$group" ]; then
  k=${group%/*}; n=${group#*/}
  tiles=$(echo $tiles | tr ' ' '\n' | awk -v k=$k -v n=$n 'NF && (NR-1)%n==k-1' | tr '\n' ' ')
fi

if [ -n "$list" ]; then
  for tile in $tiles; do
    left=""; for c in $conds; do done_cond $tile $c || left="$left $c"; done
    d=$([ -f "$decomp/T${tile}_simul_params.npz" ] && echo "decomp ok" || echo "decomp -")
    echo "$tile  [$d]  left:${left:- none}"
  done
  echo "$(echo $tiles | wc -w) tiles (excluded: ${exclude:-none})"; exit 0
fi

rest=$(for c in $conds; do [[ " $first " == *" $c "* ]] || echo $c; done | tr '\n' ' ')
first=$(for c in $first; do if [[ " $conds " == *" $c "* ]]; then echo $c; fi; done | tr '\n' ' ')
if [ -n "${first// }" ]; then passes=("$first" "$rest"); else passes=("$conds"); fi
mkdir -p "$out" "$decomp"
echo "tiles: $tiles -> $out"
t_all=$(date +%s)
for pi in "${!passes[@]}"; do
  pconds=${passes[$pi]}
  [ -z "${pconds// }" ] && continue
  echo "================ pass $((pi + 1)): $pconds"
  for tile in $tiles; do
    t0=$(date +%s)
    pre=$decomp/T${tile}_simul
    m=$(fill "$matrix" $tile); ph=$(fill "$phasing" $tile); cl=$(fill "$clmap" $tile)
    for f in "$m" "$ph" "$cl"; do
      [ -f "$f" ] || { echo "missing $f: tile $tile skipped"; continue 2; }
    done
    left=""; for c in $pconds; do done_cond $tile $c || left="$left $c"; done
    [ -z "$left" ] && { echo "== $tile: pass $((pi + 1)) done before, skip"; continue; }
    echo "################ tile $tile  ($(date '+%m-%d %H:%M'))"
    if [ ! -f "${pre}_params.npz" ]; then
      echo "== $tile decomposition (log $pre.log)"
      python3 "$code/cif_decompose.py" --root "$root" --lane $lane --tile $tile --cycles $cycles \
        --matrix "$m" --phasing "$ph" --cluster-oligo "$cl" --oligos "$oligos" \
        --threads $threads --out "$decomp" > "$pre.log" 2>&1
    fi
    t1=$(date +%s)
    for c in $left; do
      echo "== $tile generate $c"
      python3 "$code/generate_cif.py" --threads $threads --decomp "$pre" --root "$root" --oligos "$oligos" \
        --out-root "$out/T${tile}_$c" $(opts_of $c)
    done
    t2=$(date +%s)
    echo "== $tile done: decomposition $(( (t1-t0)/60 )) min, generation $(( (t2-t1)/60 )) min"
  done
done
echo "all done in $(( ($(date +%s)-t_all)/60 )) min"
