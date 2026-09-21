#!/usr/bin/env bash
# ============================================================
#  03_peaks.sh — MACS3 피크 콜링 + 리플리케이트 합쳐 consensus 피크
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/03_peaks.sh
#  샘플별 assay/peak_mode(samples.tsv)에 따라 자동 선택:
#    ATAC            : narrow, --nomodel, --keep-dup all, q<0.01, summits
#    TF (Sox2 등)    : narrow, q<0.01, control(IgG) 있으면 -c 사용
#    histone narrow  : (H3K27ac) narrow, q<0.05
#    histone broad   : (H3K4me1, H3K27me3) --broad, q<0.05
#  결과: results/peaks/<sample>/  및  results/peaks/consensus/<group>.consensus.bed
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true   # macOS 기본 256개 제한 완화 (deeptools 임시파일)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
mkdir -p "$PEAK_DIR/consensus" "$LOG_DIR"

MAP="$PEAK_DIR/consensus/.group_map.tsv"; : > "$MAP"   # group <TAB> peakfile (macOS bash 3.2 호환)

while IFS=$'\t' read -r sid group assay mode f1 f2 ctrl inc note; do
  [[ "$sid" == "sample_id" || -z "$sid" ]] && continue
  [[ "$inc" != "yes" || "$assay" == "control" ]] && continue
  bam="$BAM_DIR/$sid.filt.bam"
  [[ -f "$bam" ]] || { echo "[$sid] BAM 없음 — 02_align.sh 먼저"; continue; }
  out="$PEAK_DIR/$sid"; mkdir -p "$out"

  ctrl_opt=""
  if [[ "$ctrl" != "-" && -f "$BAM_DIR/$ctrl.filt.bam" ]]; then ctrl_opt="-c $BAM_DIR/$ctrl.filt.bam"; fi

  case "$assay:$mode" in
    ATAC:*)        opts="--nomodel --keep-dup all -q 0.01 --call-summits"; peakfile="$out/${sid}_peaks.narrowPeak" ;;
    TF:*)          opts="-q 0.01 --call-summits";                            peakfile="$out/${sid}_peaks.narrowPeak" ;;
    histone:broad) opts="--broad --broad-cutoff 0.1 -q 0.05";               peakfile="$out/${sid}_peaks.broadPeak" ;;
    *)             opts="-q 0.05";                                           peakfile="$out/${sid}_peaks.narrowPeak" ;;
  esac

  if [[ ! -f "$peakfile" ]]; then
    echo "[$sid] MACS3 ($assay/$mode) ${ctrl_opt:+with control}"
    macs3 callpeak -t "$bam" $ctrl_opt -f BAMPE -g "$GSIZE" -n "$sid" --outdir "$out" $opts > "$LOG_DIR/$sid.macs3.log" 2>&1
  fi
  echo "[$sid] 피크 수: $(wc -l < "$peakfile")"

  printf "%s\t%s\n" "$group" "$peakfile" >> "$MAP"
done < "$SAMPLES"

echo; echo "== consensus 피크 (리플리케이트 2개 이상에서 겹치는 영역; 리플리케이트 1개면 그대로)"
for g in $(cut -f1 "$MAP" | awk '!seen[$0]++'); do
  files=($(awk -v g="$g" -F'\t' '$1==g{print $2}' "$MAP")); n=${#files[@]}
  cons="$PEAK_DIR/consensus/$g.consensus.bed"
  cat "${files[@]}" | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > "$cons.tmp"
  if (( n >= 2 )); then
    # 병합 영역마다 몇 개의 리플리케이트와 겹치는지 세고 >=2 만 남김
    cp "$cons.tmp" "$cons.cnt"
    for f in "${files[@]}"; do
      bedtools intersect -c -a "$cons.cnt" -b "$f" | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,($4>0?1:0)}' > "$cons.cnt2"
      if [[ -f "$cons.sum" ]]; then paste "$cons.sum" <(cut -f4 "$cons.cnt2") | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4+$5}' > "$cons.sum2"; mv "$cons.sum2" "$cons.sum"
      else cp "$cons.cnt2" "$cons.sum"; fi
    done
    awk '$4>=2' "$cons.sum" | cut -f1-3 > "$cons"; rm -f "$cons.cnt" "$cons.cnt2" "$cons.sum"
  else
    cp "$cons.tmp" "$cons"
  fi
  rm -f "$cons.tmp"
  printf "  %-20s reps=%d  consensus=%s\n" "$g" "$n" "$(wc -l < "$cons")"
done

echo; echo "다음: bash $SCRIPT_DIR/04_compare.sh"
