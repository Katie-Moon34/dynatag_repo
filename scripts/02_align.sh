#!/usr/bin/env bash
# ============================================================
#  02_align.sh — 트리밍 → bowtie2 정렬 → 필터/중복제거 → bigWig
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/02_align.sh            # include=yes 전부
#  bash ~/Documents/hc_epigenetics/scripts/02_align.sh MY_Sox2_1  # 특정 샘플만
#  샘플당 M1 Pro에서 대략 10~40분. 완료된 샘플은 건너뜁니다.
#  결과: data/bam/<sample>.filt.bam (분석용),  results/bigwig/<sample>.cpm.bw (IGV용)
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true   # macOS 기본 256개 제한 완화 (deeptools 임시파일)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
mkdir -p "$TRIM_DIR" "$BAM_DIR" "$BW_DIR" "$QC_DIR" "$LOG_DIR"
ONLY="${1:-}"

fastq_path() {  # ENA에서 받은 것과 local/ 파일을 같은 규칙으로 찾음
  local sid=$1 r=$2 f=$3
  if [[ "$f" == http* ]]; then echo "$FASTQ_DIR/${sid}_R${r}.fastq.gz"; else echo "$FASTQ_DIR/$f"; fi
}

while IFS=$'\t' read -r sid group assay mode f1 f2 ctrl inc note; do
  [[ "$sid" == "sample_id" || -z "$sid" ]] && continue
  [[ "$inc" != "yes" ]] && continue
  [[ -n "$ONLY" && "$sid" != "$ONLY" ]] && continue
  filt="$BAM_DIR/$sid.filt.bam"
  if [[ -f "$filt.done" ]]; then echo "[$sid] 완료됨 — 건너뜀"; continue; fi
  r1=$(fastq_path "$sid" 1 "$f1"); r2=$(fastq_path "$sid" 2 "$f2")
  [[ -f "$r1" && -f "$r2" ]] || { echo "[$sid] FASTQ 없음: $r1 / $r2 — 건너뜀"; continue; }
  log="$LOG_DIR/$sid.align.log"; echo "[$sid] 시작 ($assay) → 로그 $log"

  # 1) 어댑터 트리밍 + QC 리포트
  t1="$TRIM_DIR/${sid}_R1.fq.gz"; t2="$TRIM_DIR/${sid}_R2.fq.gz"
  if [[ ! -f "$t2" ]]; then
    fastp -i "$r1" -I "$r2" -o "$t1" -O "$t2" -w "$THREADS" \
      --detect_adapter_for_pe --trim_poly_g \
      -j "$QC_DIR/$sid.fastp.json" -h "$QC_DIR/$sid.fastp.html" >> "$log" 2>&1
  fi

  # 2) 정렬 (CUT&Tag/CUT&RUN/ATAC 공통 권장 설정)
  raw="$BAM_DIR/$sid.raw.bam"
  if [[ ! -f "$raw" ]]; then
    bowtie2 -p "$THREADS" --very-sensitive --no-mixed --no-discordant --dovetail -I 10 -X 1000 \
      -x "$BT2_INDEX" -1 "$t1" -2 "$t2" 2> "$QC_DIR/$sid.bowtie2.txt" \
      | samtools sort -@ "$THREADS" -n -o "$raw" - 2>> "$log"
  fi

  # 3) 필터: 제대로 짝지어진 리드, MAPQ>=30, chrM 제외, 중복 제거, blacklist 제외
  samtools fixmate -@ "$THREADS" -m "$raw" - \
    | samtools sort -@ "$THREADS" - \
    | samtools markdup -@ "$THREADS" -r - "$BAM_DIR/$sid.dedup.bam" 2>> "$log"
  samtools index "$BAM_DIR/$sid.dedup.bam"
  chroms=$(samtools idxstats "$BAM_DIR/$sid.dedup.bam" | cut -f1 | grep -v -E '^(chrM|\*)$' | grep -v -E '_random|_alt|chrUn' | tr '\n' ' ')
  samtools view -@ "$THREADS" -b -q 30 -f 2 -F 1804 "$BAM_DIR/$sid.dedup.bam" $chroms \
    | bedtools intersect -v -abam stdin -b "$BLACKLIST" > "$filt"
  samtools index "$filt"

  # 4) ATAC은 Tn5 삽입 위치 보정(+4/-5 shift)
  if [[ "$assay" == "ATAC" ]]; then
    alignmentSieve -p "$THREADS" --ATACshift -b "$filt" -o "$BAM_DIR/$sid.shift.tmp.bam" >> "$log" 2>&1
    samtools sort -@ "$THREADS" -o "$filt" "$BAM_DIR/$sid.shift.tmp.bam" && rm "$BAM_DIR/$sid.shift.tmp.bam"
    samtools index "$filt"
  fi

  # 5) 간단 통계 + bigWig (CPM 정규화, IGV에서 바로 열림)
  {
    echo -e "sample\traw_pairs\tdedup_reads\tfilt_reads"
    echo -e "$sid\t$(samtools view -c -f 64 "$raw")\t$(samtools view -c "$BAM_DIR/$sid.dedup.bam")\t$(samtools view -c "$filt")"
  } > "$QC_DIR/$sid.counts.tsv"
  bamCoverage -p "$THREADS" -b "$filt" -o "$BW_DIR/$sid.cpm.bw" --binSize 10 \
    --normalizeUsing CPM --extendReads --blackListFileName "$BLACKLIST" >> "$log" 2>&1

  rm -f "$raw" "$BAM_DIR/$sid.dedup.bam" "$BAM_DIR/$sid.dedup.bam.bai" "$t1" "$t2"   # 중간 파일 정리 (공간 절약)
  touch "$filt.done"; echo "[$sid] 완료: $(cat "$QC_DIR/$sid.counts.tsv" | tail -1)"
done < "$SAMPLES"

echo; echo "QC 요약:"; awk 'FNR==1 && NR!=1{next}1' "$QC_DIR"/*.counts.tsv 2>/dev/null | column -t
echo "다음: bash $SCRIPT_DIR/03_peaks.sh"
