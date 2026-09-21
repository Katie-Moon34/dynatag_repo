#!/usr/bin/env bash
# ============================================================
#  05_differential.sh — 신호 강도 기반 HC-특이 / SC-특이 열린 영역 (피크 유무 대신 CPM 비교)
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/05_differential.sh
#  왜: 04단계는 "피크가 불렸나"로 특이 영역을 정했는데, HC ATAC이 얕게 시퀀싱돼
#      HC-특이가 1,442개로 과소평가됨. 여기서는 모든 ATAC 피크 union 위에서
#      각 샘플의 신호(CPM)를 직접 재서 log2 fold-change 로 정의합니다.
#  기준: |log2FC| >= 1, 리플리케이트 모두 같은 방향, 높은 쪽 그룹 평균 CPM >= MIN_SIGNAL
#  결과 (results/differential/):
#    atac_counts.tsv            union 피크 × 샘플 CPM 표
#    HC_specific.bed / SC_specific.bed / shared.bed        P1 HC vs P1 SC
#    P1SC_open_P21_closed.bed / P21_retained.bed            P1 SC vs P21 SC (성숙 중 닫힘/유지)
#    HC_enhancers.bed           HC-특이 중 프로모터가 아닌(원거리, |TSS|>2kb) 영역 = "hair cell enhancer" 후보
#    summary.txt
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
OUT="$PROJECT_DIR/results/differential"; mkdir -p "$OUT" "$LOG_DIR"
MIN_SIGNAL="${MIN_SIGNAL:-0.5}"; LFC="${LFC:-1}"

# 1) union 피크: 모든 ATAC 개별 샘플 피크를 합침 (consensus보다 넓게 — 감도 문제를 피하기 위해)
atac_ids=$(awk -F'\t' 'NR>1 && $8=="yes" && $3=="ATAC"{print $1}' "$SAMPLES")
for s in $atac_ids; do cat "$PEAK_DIR/$s/${s}_peaks.narrowPeak"; done | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > "$OUT/atac_union_all.bed"
echo "ATAC union (개별 샘플 피크 합집합): $(wc -l < "$OUT/atac_union_all.bed") 영역"

# 2) 각 ATAC 샘플의 평균 CPM
bws=""; labels=""
for s in $atac_ids; do bws="$bws $BW_DIR/$s.cpm.bw"; labels="$labels $s"; done
multiBigwigSummary BED-file --BED "$OUT/atac_union_all.bed" -b $bws --labels $labels -p "$THREADS" \
  -o "$OUT/atac_counts.npz" --outRawCounts "$OUT/atac_counts.tsv" > "$LOG_DIR/differential.log" 2>&1
sed -i.bak "1s/[#']//g" "$OUT/atac_counts.tsv" && rm -f "$OUT/atac_counts.tsv.bak"

# 3) 그룹 비교 (python/pandas)
python3 - "$OUT" "$SAMPLES" "$MIN_SIGNAL" "$LFC" <<'EOF'
import sys, pandas as pd, numpy as np
out, samples, min_sig, lfc = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
df = pd.read_csv(f"{out}/atac_counts.tsv", sep="\t")
df.columns = [c.strip() for c in df.columns]
df = df.rename(columns={"chr":"chrom"})
ss = pd.read_csv(samples, sep="\t")
grp = dict(zip(ss.sample_id, ss.group))
sample_cols = [c for c in df.columns if c in grp]
df[sample_cols] = df[sample_cols].fillna(0)
# reads-in-peaks 정규화: 샘플마다 피크 안 신호 총량(=신호 대 잡음)이 크게 달라 CPM 만으로는 비교 불가.
# 각 샘플을 union 피크 위 신호 합이 같아지도록 스케일링 (DESeq2/TMM 대신 쓰는 단순한 크기 인자)
tot = df[sample_cols].sum(); sf = tot.mean() / tot
df[sample_cols] = df[sample_cols] * sf
sf_txt = "\n".join(f"  scale_factor\t{c}\t{sf[c]:.3f}\t(in-peak sum before: {tot[c]:.0f})" for c in sample_cols)
groups = {}
for c in sample_cols: groups.setdefault(grp[c], []).append(c)
for g, cols in groups.items(): df[g+"_mean"] = df[cols].mean(axis=1)
pc = 0.05
def call(a, b, name_a, name_b):
    """a,b = group names. returns labels: name_a-specific / name_b-specific / shared / low"""
    la = np.log2(df[a+"_mean"]+pc) - np.log2(df[b+"_mean"]+pc)
    ca, cb = groups[a], groups[b]
    a_up = (df[ca].min(axis=1).values[:,None] > df[cb].values).all(axis=1)  # 모든 a rep > 모든 b rep
    b_up = (df[cb].min(axis=1).values[:,None] > df[ca].values).all(axis=1)
    lab = np.where((la>=lfc)&a_up&(df[a+"_mean"]>=min_sig), name_a+"_specific",
          np.where((la<=-lfc)&b_up&(df[b+"_mean"]>=min_sig), name_b+"_specific",
          np.where((df[a+"_mean"]>=min_sig)&(df[b+"_mean"]>=min_sig), "shared", "low")))
    return la, lab
res = {}
if "P1HC_ATAC" in groups and "P1SC_ATAC" in groups:
    df["log2FC_HC_vs_SC"], df["class_HC_vs_SC"] = call("P1HC_ATAC","P1SC_ATAC","HC","SC")
    for k,f in [("HC_specific","HC_specific"),("SC_specific","SC_specific"),("shared","shared")]:
        sub = df[df.class_HC_vs_SC==k]; sub[["chrom","start","end"]].to_csv(f"{out}/{f}.bed", sep="\t", header=False, index=False)
        res[f] = len(sub)
if "P1SC_ATAC" in groups and "P21cSC_ATAC" in groups:
    df["log2FC_P1SC_vs_P21SC"], cl = call("P1SC_ATAC","P21cSC_ATAC","P1SC","P21SC")
    df["class_P1SC_vs_P21SC"] = cl
    df[df.class_P1SC_vs_P21SC=="P1SC_specific"][["chrom","start","end"]].to_csv(f"{out}/P1SC_open_P21_closed.bed", sep="\t", header=False, index=False)
    df[df.class_P1SC_vs_P21SC.isin(["shared","P21SC_specific"])][["chrom","start","end"]].to_csv(f"{out}/P21_retained.bed", sep="\t", header=False, index=False)
    res["P1SC_open_P21_closed"] = int((df.class_P1SC_vs_P21SC=="P1SC_specific").sum())
    res["P21_retained"] = int(df.class_P1SC_vs_P21SC.isin(["shared","P21SC_specific"]).sum())
    res["P21_gained"] = int((df.class_P1SC_vs_P21SC=="P21SC_specific").sum())
df.to_csv(f"{out}/atac_union_table.tsv", sep="\t", index=False)
with open(f"{out}/summary.txt","w") as fh:
    fh.write(f"union regions\t{len(df)}\nthresholds\t|log2FC|>={lfc}, all reps concordant, group mean (in-peak normalised) >={min_sig}\n{sf_txt}\n")
    for k,v in res.items(): fh.write(f"{k}\t{v}\n")
print(open(f"{out}/summary.txt").read())
EOF

# 4) HC 인핸서 후보 = HC-특이 중 원거리(|TSS 거리| > 2 kb) — HOMER annotation
if [[ -d "$CONDA_PREFIX/share/homer/data/genomes/mm10" && -s "$OUT/HC_specific.bed" ]]; then
  annotatePeaks.pl "$OUT/HC_specific.bed" mm10 > "$OUT/HC_specific.annot.tsv" 2>> "$LOG_DIR/differential.log"
  awk -F'\t' 'NR>1 && ($10>2000 || $10<-2000){print $2"\t"$3-1"\t"$4"\t"$16}' "$OUT/HC_specific.annot.tsv" | sort -k1,1 -k2,2n > "$OUT/HC_enhancers.bed"
  annotatePeaks.pl "$OUT/SC_specific.bed" mm10 > "$OUT/SC_specific.annot.tsv" 2>> "$LOG_DIR/differential.log"
  awk -F'\t' 'NR>1 && ($10>2000 || $10<-2000){print $2"\t"$3-1"\t"$4"\t"$16}' "$OUT/SC_specific.annot.tsv" | sort -k1,1 -k2,2n > "$OUT/SC_enhancers.bed"
  echo "HC_enhancers (HC-특이, 원거리)	$(wc -l < "$OUT/HC_enhancers.bed")" | tee -a "$OUT/summary.txt"
  echo "SC_enhancers (SC-특이, 원거리)	$(wc -l < "$OUT/SC_enhancers.bed")" | tee -a "$OUT/summary.txt"
else
  echo "(HOMER mm10 없음 — 프로모터/원거리 구분 생략; HC_specific.bed 를 그대로 사용)"; cp "$OUT/HC_specific.bed" "$OUT/HC_enhancers.bed"
fi
echo; echo "=========== 완료: $OUT ==========="
