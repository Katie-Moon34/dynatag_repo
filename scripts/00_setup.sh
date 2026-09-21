#!/usr/bin/env bash
# ============================================================
#  00_setup.sh — 소프트웨어 설치 + 참조 게놈 준비 (한 번만 실행)
# ------------------------------------------------------------
#  Terminal에서:
#     bash ~/Documents/hc_epigenetics/scripts/00_setup.sh
#  걸리는 시간: 소프트웨어 10~20분 + 게놈 인덱스 다운로드(~3.5 GB) 네트워크에 따라 10~30분
#  중간에 끊겨도 다시 실행하면 이미 끝난 단계는 건너뜁니다.
# ============================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"

echo "== [1/5] Apple Silicon / Rosetta 확인"
if [[ "$(uname -m)" == "arm64" ]]; then
  if /usr/bin/pgrep -q oahd; then
    echo "   Rosetta 2 설치됨"
  else
    echo "   Rosetta 2가 없습니다. 설치합니다 (비밀번호를 물어볼 수 있습니다)..."
    softwareupdate --install-rosetta --agree-to-license
  fi
else
  echo "   Intel Mac — Rosetta 불필요"
fi

echo "== [2/5] conda 확인"
if [[ -x "$HOME/miniconda3/bin/conda" ]]; then
  CONDA_BASE="$HOME/miniconda3"
elif [[ -x "$HOME/miniforge3/bin/conda" ]]; then
  CONDA_BASE="$HOME/miniforge3"
else
  echo "   conda를 못 찾았습니다 (~/miniconda3 또는 ~/miniforge3). 중단합니다."; exit 1
fi
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"
echo "   사용: $CONDA_BASE ($(conda --version))"

echo "== [3/5] conda 환경 '$CONDA_ENV' 만들기 (Intel/osx-64 빌드 — bioconda 툴 대부분이 ARM 빌드가 없어서)"
if conda env list | awk '{print $1}' | grep -qx "$CONDA_ENV"; then
  echo "   이미 있음 — 건너뜀 (다시 만들려면: conda env remove -n $CONDA_ENV)"
else
  # libmamba solver가 있으면 훨씬 빠릅니다. 없으면 기본 solver로 진행.
  SOLVER_OPT=""
  if conda list -n base 2>/dev/null | grep -q conda-libmamba-solver; then SOLVER_OPT="--solver=libmamba"; fi
  CONDA_SUBDIR=osx-64 conda env create $SOLVER_OPT -f "$PROJECT_DIR/environment.yml"
  conda activate "$CONDA_ENV"
  conda env config vars set CONDA_SUBDIR=osx-64
  conda deactivate
fi
conda activate "$CONDA_ENV"
echo "   설치 확인:"
for t in fastp bowtie2 samtools bedtools bamCoverage macs3 homer2 bedGraphToBigWig; do
  printf "     %-18s %s\n" "$t" "$(command -v $t >/dev/null && echo OK || echo MISSING)"
done

echo "== [4/5] 폴더 구조"
mkdir -p "$FASTQ_DIR" "$TRIM_DIR" "$BAM_DIR" "$BW_DIR" "$PEAK_DIR" "$CMP_DIR" "$QC_DIR" "$LOG_DIR" "$REF_DIR"
echo "   데이터: $DATA_DIR"
echo "   결과:   $PROJECT_DIR/results"

echo "== [5/5] 참조 게놈 (mm10)"
cd "$REF_DIR"
if [[ ! -f "$CHROM_SIZES" ]]; then
  curl -L -o "$CHROM_SIZES" https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes
fi
if [[ ! -f "$BLACKLIST" ]]; then
  curl -L -o mm10-blacklist.v2.bed.gz https://github.com/Boyle-Lab/Blacklist/raw/master/lists/mm10-blacklist.v2.bed.gz
  gunzip -f mm10-blacklist.v2.bed.gz
fi
if [[ ! -f "${BT2_INDEX}.1.bt2" ]]; then
  echo "   bowtie2 mm10 인덱스 다운로드 (~3.5 GB)..."
  mkdir -p mm10
  curl -L -C - -o mm10.zip https://genome-idx.s3.amazonaws.com/bt/mm10.zip
  unzip -o -q mm10.zip -d mm10
  # zip 안에 하위폴더가 있는 경우 정리
  if [[ ! -f mm10/mm10.1.bt2 ]]; then f=$(find mm10 -name 'mm10.1.bt2' | head -1); [[ -n "$f" ]] && mv "$(dirname "$f")"/* mm10/; fi
  rm -f mm10.zip
fi
echo "   bowtie2 인덱스: ${BT2_INDEX}.1.bt2 $( [[ -f ${BT2_INDEX}.1.bt2 ]] && echo OK || echo MISSING)"

# HOMER mm10 annotation (피크 annotation/모티프용, ~1 GB). 실패해도 파이프라인은 돌아갑니다.
HOMER_CFG="$CONDA_PREFIX/share/homer/configureHomer.pl"
if [[ -f "$HOMER_CFG" ]] && [[ ! -d "$CONDA_PREFIX/share/homer/data/genomes/mm10" ]]; then
  echo "   HOMER mm10 설치 (선택, ~1 GB)..."
  perl "$HOMER_CFG" -install mm10 || echo "   (HOMER mm10 설치 실패 — 04단계 annotation만 건너뜁니다)"
fi

echo
echo "=========== 세팅 완료 ==========="
echo "다음: samples.tsv 를 열어 include 열을 확인한 뒤"
echo "      bash $SCRIPT_DIR/01_download.sh"
