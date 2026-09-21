#!/usr/bin/env bash
# ============================================================
#  06_author_peaks.sh — 저자(Tao 2021)가 GEO에 올린 피크 파일을 받아 우리 재분석 피크와 비교
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/06_author_peaks.sh
#  GSE150000_RAW.tar (109 MB) → data/author/ 에 풀고, 파일마다
#  "저자 피크 중 우리 consensus 피크와 겹치는 비율"을 모든 그룹에 대해 계산합니다.
#  결과: results/author_peaks/overlap_matrix.tsv  (행 = 저자 파일, 열 = 우리 그룹)
#        같은 실험끼리는 높게(보통 0.6~0.9), 다른 실험끼리는 낮게 나와야 정상.
# ============================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
ADIR="$DATA_DIR/author"; OUT="$PROJECT_DIR/results/author_peaks"; mkdir -p "$ADIR" "$OUT"
URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE150nnn/GSE150000/suppl/GSE150000_RAW.tar"

cd "$ADIR"
if [[ ! -f GSE150000_RAW.tar.done ]]; then
  echo "다운로드: $URL"
  curl -L -C - --retry 5 -o GSE150000_RAW.tar "$URL"
  tar -xf GSE150000_RAW.tar && touch GSE150000_RAW.tar.done
fi
for f in *.gz; do [[ -f "$f" ]] && gunzip -f "$f"; done 2>/dev/null || true
echo; echo "== 저자 파일 목록:"; ls -la | awk 'NR>3{printf "  %-60s %8.1f MB\n",$9,$5/1048576}'

peakfiles=$(ls *Peak* *.bed 2>/dev/null | grep -v -i "readme" || true)
[[ -n "$peakfiles" ]] || { echo "피크 형식 파일(narrowPeak/broadPeak/bed)이 없습니다. 위 목록을 확인하세요."; exit 0; }

python3 - "$ADIR" "$PEAK_DIR/consensus" "$OUT" <<'EOF'
import sys, os, glob, numpy as np, pandas as pd
adir, cdir, out = sys.argv[1:4]
def load_bed(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#","track","browser")): continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3: continue
            c = f[0] if f[0].startswith("chr") else "chr"+f[0]
            try: d.setdefault(c, []).append((int(f[1]), int(f[2])))
            except ValueError: continue
    return {c: np.array(sorted(v)) for c, v in d.items()}
def frac_overlap(a, b):
    """fraction of intervals in a that overlap any interval in b"""
    n = hit = 0
    for c, ia in a.items():
        n += len(ia)
        if c not in b: continue
        ib = b[c]; starts, ends = ib[:,0], ib[:,1]
        # for each a interval, check any b with start < a_end and end > a_start
        order = np.argsort(starts); starts_s = starts[order]; ends_s = ends[order]
        cummax_end = np.maximum.accumulate(ends_s)
        idx = np.searchsorted(starts_s, ia[:,1], side="left")  # b intervals with start < a_end
        ok = idx > 0
        hit += int(np.sum(ok & (cummax_end[np.clip(idx-1,0,None)] > ia[:,0])))
    return n, hit
cons = {os.path.basename(f).replace(".consensus.bed",""): load_bed(f) for f in sorted(glob.glob(f"{cdir}/*.consensus.bed"))}
files = sorted(f for f in os.listdir(adir) if ("Peak" in f or f.endswith(".bed")) and "readme" not in f.lower())
rows_fwd, rows_rev = [], []
for f in files:
    a = load_bed(os.path.join(adir, f)); na = sum(len(v) for v in a.values())
    r1 = {"author_file": f, "n_author_peaks": na}; r2 = {"author_file": f}
    for g, cb in cons.items():
        n, h = frac_overlap(a, cb); r1[g] = round(h/n, 2) if n else 0
        n2, h2 = frac_overlap(cb, a); r2[g] = round(h2/n2, 2) if n2 else 0
    rows_fwd.append(r1); rows_rev.append(r2)
fwd = pd.DataFrame(rows_fwd); rev = pd.DataFrame(rows_rev)
fwd.to_csv(f"{out}/overlap_matrix.tsv", sep="\t", index=False)
rev.to_csv(f"{out}/overlap_matrix_reverse.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("\n== (A) 저자 피크 중 우리 consensus 와 겹치는 비율  (행: 저자 파일 / 열: 우리 그룹)"); print(fwd.to_string(index=False))
print("\n== (B) 우리 consensus 피크 중 저자 피크와 겹치는 비율  (같은 실험끼리 높아야 정상)"); print(rev.to_string(index=False))
EOF
echo; echo "=========== 완료: $OUT/overlap_matrix.tsv ==========="
