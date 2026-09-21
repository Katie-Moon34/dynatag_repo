#!/usr/bin/env bash
# ============================================================
#  01_download.sh — samples.tsv에서 include=yes 인 공개 데이터 FASTQ를 ENA에서 받습니다
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/01_download.sh
#  - 끊기면 다시 실행: 이어받기(-C -) 되고 완료된 파일은 건너뜁니다.
#  - 시작 전 여유 공간을 확인해서 config.sh의 MIN_FREE_GB 보다 적으면 멈춥니다.
#  - 내 데이터(local/...)는 여기서 받지 않습니다. data/fastq/local/ 에 직접 넣으세요.
# ============================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
mkdir -p "$FASTQ_DIR/local" "$LOG_DIR"

free_gb=$(df -g "$DATA_DIR" | awk 'NR==2{print $4}')
echo "여유 공간: ${free_gb} GB (요구: ${MIN_FREE_GB} GB)"
if (( free_gb < MIN_FREE_GB )); then
  echo "여유 공간이 부족합니다. 파일을 정리하거나 config.sh의 DATA_DIR를 외장 SSD로 바꾸세요."; exit 1
fi

n_ok=0; n_skip=0
while IFS=$'\t' read -r sid group assay mode f1 f2 ctrl inc note; do
  [[ "$sid" == "sample_id" || -z "$sid" ]] && continue
  [[ "$inc" != "yes" ]] && continue
  [[ "$f1" != http* ]] && { echo "[$sid] 로컬 데이터 — 건너뜀"; continue; }
  for r in 1 2; do
    url=$([[ $r == 1 ]] && echo "$f1" || echo "$f2")
    out="$FASTQ_DIR/${sid}_R${r}.fastq.gz"
    if [[ -f "$out.done" ]]; then n_skip=$((n_skip+1)); continue; fi
    echo "[$sid] R$r 다운로드: $url"
    curl -L -C - --retry 5 --retry-delay 10 -o "$out" "$url"
    # gzip 무결성 확인
    if gzip -t "$out" 2>/dev/null; then touch "$out.done"; n_ok=$((n_ok+1))
    else echo "   !! $out 손상 — 삭제 후 다시 실행하세요"; rm -f "$out"; exit 1; fi
  done
done < "$SAMPLES"

echo
echo "완료: 새로 받은 파일 $n_ok 개, 이미 있던 파일 $n_skip 개"
echo "FASTQ 위치: $FASTQ_DIR"
du -sh "$FASTQ_DIR"
echo "다음: bash $SCRIPT_DIR/02_align.sh"
