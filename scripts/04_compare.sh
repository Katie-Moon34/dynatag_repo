#!/usr/bin/env bash
# ============================================================
#  04_compare.sh — 내 피크(Sox2, β-catenin, 히스톤) ↔ ATAC-seq 대조
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/04_compare.sh
#  만드는 것 (results/compare/):
#   1. atac_sets/           P1 HC-특이 / SC-특이 / 공통 ATAC 피크 BED
#   2. overlap_summary.tsv  각 피크 세트가 ATAC 열린 영역과 겹치는 비율 (+무작위 기대치)
#   3. <group>.in_ATAC.bed / .not_in_ATAC.bed   내 피크를 열린/닫힌 크로마틴으로 분리
#   4. heatmap_*.png        HC/SC-특이 ATAC 피크 위에 모든 샘플 신호 히트맵
#   5. correlation.png      전체 샘플 bigWig 상관관계
#   6. annot/<group>.annot.tsv   HOMER 가장 가까운 유전자 annotation
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true   # macOS 기본 256개 제한 완화 (deeptools 임시파일)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
CONS="$PEAK_DIR/consensus"; SETS="$CMP_DIR/atac_sets"; mkdir -p "$SETS" "$CMP_DIR/annot" "$LOG_DIR"

# ---- 1. ATAC 피크 세트 ----------------------------------------------------
atac_groups=$(awk -F'\t' 'NR>1 && $8=="yes" && $3=="ATAC"{print $2}' "$SAMPLES" | awk '!s[$0]++')
[[ -n "$atac_groups" ]] || { echo "include=yes 인 ATAC 샘플이 없습니다."; exit 1; }
for g in $atac_groups; do cat "$CONS/$g.consensus.bed"; done | sort -k1,1 -k2,2n | bedtools merge > "$SETS/ATAC_union.bed"
echo "ATAC 그룹: $atac_groups  → union $(wc -l < "$SETS/ATAC_union.bed") 영역"

HC="$CONS/P1HC_ATAC.consensus.bed"; SC="$CONS/P1SC_ATAC.consensus.bed"
if [[ -f "$HC" && -f "$SC" ]]; then
  bedtools intersect -v -a "$HC" -b "$SC" > "$SETS/P1_HC_specific.bed"
  bedtools intersect -v -a "$SC" -b "$HC" > "$SETS/P1_SC_specific.bed"
  bedtools intersect -u -a "$HC" -b "$SC" > "$SETS/P1_shared.bed"
  printf "  HC-특이 %s / SC-특이 %s / 공통 %s\n" "$(wc -l < "$SETS/P1_HC_specific.bed")" "$(wc -l < "$SETS/P1_SC_specific.bed")" "$(wc -l < "$SETS/P1_shared.bed")"
fi
if [[ -f "$SC" && -f "$CONS/P21cSC_ATAC.consensus.bed" ]]; then
  bedtools intersect -v -a "$SC" -b "$CONS/P21cSC_ATAC.consensus.bed" > "$SETS/SC_open_P1_closed_P21.bed"   # 성숙하며 닫히는 영역
fi

# ---- 2. 겹침 비율 표 -------------------------------------------------------
genome_bed="$REF_DIR/mm10.genome"; grep -v -E '_|chrM' "$CHROM_SIZES" > "$genome_bed"
SUM="$CMP_DIR/overlap_summary.tsv"
echo -e "peak_set\tn_peaks\tvs_set\tn_overlap\tfrac_overlap\tfrac_expected_random\tenrichment" > "$SUM"
overlap_row() {  # A(피크세트) B(ATAC세트)
  local a=$1 b=$2 na nb no frac exp enr
  na=$(wc -l < "$a"); no=$(bedtools intersect -u -a "$a" -b "$b" | wc -l)
  # 무작위 기대치: A를 게놈에 셔플(블랙리스트 제외)해서 B와 겹치는 비율
  exp=$(bedtools shuffle -i "$a" -g "$genome_bed" -excl "$BLACKLIST" -seed 1 2>/dev/null \
        | bedtools intersect -u -a stdin -b "$b" | wc -l)
  frac=$(awk -v n="$na" -v o="$no" 'BEGIN{printf "%.3f", (n?o/n:0)}')
  local efrac; efrac=$(awk -v n="$na" -v o="$exp" 'BEGIN{printf "%.3f", (n?o/n:0)}')
  enr=$(awk -v f="$frac" -v e="$efrac" 'BEGIN{printf "%.1f", (e>0?f/e:0)}')
  echo -e "$(basename "$a" .consensus.bed)\t$na\t$(basename "$b" .bed)\t$no\t$frac\t$efrac\t$enr" >> "$SUM"
}
for f in "$CONS"/*.consensus.bed; do
  g=$(basename "$f" .consensus.bed)
  for s in "$SETS"/*.bed; do overlap_row "$f" "$s"; done
  # 내 피크를 열린/닫힌 크로마틴으로 분리
  bedtools intersect -u -a "$f" -b "$SETS/ATAC_union.bed" > "$CMP_DIR/$g.in_ATAC.bed"
  bedtools intersect -v -a "$f" -b "$SETS/ATAC_union.bed" > "$CMP_DIR/$g.not_in_ATAC.bed"
done
echo; column -t "$SUM"; echo

# ---- 3. 히트맵 / 프로파일 ----------------------------------------------------
bws=$(ls "$BW_DIR"/*.cpm.bw); labels=$(for b in $bws; do basename "$b" .cpm.bw; done | tr '\n' ' ')
for set in P1_HC_specific P1_SC_specific P1_shared; do
  [[ -f "$SETS/$set.bed" ]] || continue
  echo "히트맵: $set"
  computeMatrix reference-point --referencePoint center -b 3000 -a 3000 -p "$THREADS" \
    -R "$SETS/$set.bed" -S $bws --samplesLabel $labels --skipZeros \
    -o "$CMP_DIR/matrix_$set.gz" > "$LOG_DIR/heatmap_$set.log" 2>&1
  plotHeatmap -m "$CMP_DIR/matrix_$set.gz" -o "$CMP_DIR/heatmap_$set.png" \
    --colorMap Blues --heatmapHeight 12 --refPointLabel "ATAC peak" >> "$LOG_DIR/heatmap_$set.log" 2>&1
  plotProfile -m "$CMP_DIR/matrix_$set.gz" -o "$CMP_DIR/profile_$set.png" --perGroup >> "$LOG_DIR/heatmap_$set.log" 2>&1
done

# ---- 4. 샘플 간 상관관계 -------------------------------------------------------
multiBigwigSummary BED-file --BED "$SETS/ATAC_union.bed" -b $bws --labels $labels -p "$THREADS" \
  -o "$CMP_DIR/bw_summary.npz" > "$LOG_DIR/correlation.log" 2>&1
plotCorrelation -in "$CMP_DIR/bw_summary.npz" -c spearman -p heatmap --colorMap RdYlBu_r \
  --plotNumbers -o "$CMP_DIR/correlation.png" >> "$LOG_DIR/correlation.log" 2>&1

# ---- 5. HOMER annotation (mm10 설치돼 있을 때만) ----------------------------------
if [[ -d "$CONDA_PREFIX/share/homer/data/genomes/mm10" ]]; then
  for f in "$CONS"/*.consensus.bed "$SETS"/P1_*.bed; do
    [[ -f "$f" ]] || continue
    n=$(basename "$f" .bed); n=${n%.consensus}
    annotatePeaks.pl "$f" mm10 > "$CMP_DIR/annot/$n.annot.tsv" 2> "$LOG_DIR/annot_$n.log" || true
  done
  echo "annotation: $CMP_DIR/annot/"
else
  echo "(HOMER mm10 없음 — annotation 건너뜀. 00_setup.sh 재실행하면 설치 시도)"
fi

echo; echo "=========== 완료: $CMP_DIR ==========="
