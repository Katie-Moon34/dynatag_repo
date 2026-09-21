# ============================================================
#  hc_epigenetics — 프로젝트 설정 (여기만 고치면 됩니다)
# ============================================================
# 모든 스크립트가 이 파일을 읽습니다. 경로를 바꾸고 싶으면 여기서만 바꾸세요.

# 프로젝트 루트 (스크립트, 샘플 시트, 결과)
PROJECT_DIR="$HOME/Documents/hc_epigenetics"

# 큰 데이터(FASTQ, BAM)가 들어가는 곳.
# 나중에 외장 SSD를 사면 아래 한 줄만 예: "/Volumes/MySSD/hc_epigenetics_data" 로 바꾸고
# 기존 data 폴더 내용을 Finder로 옮기면 됩니다.
DATA_DIR="$PROJECT_DIR/data"

# 참조 게놈 (Tao et al. 2021과 맞추기 위해 mm10)
GENOME="mm10"
REF_DIR="$DATA_DIR/ref"
BT2_INDEX="$REF_DIR/mm10/mm10"          # bowtie2 인덱스 prefix
CHROM_SIZES="$REF_DIR/mm10.chrom.sizes"
BLACKLIST="$REF_DIR/mm10-blacklist.v2.bed"

# conda 환경 이름 (기존 ~/miniconda3 안에 생성)
CONDA_ENV="hc_epi"

# CPU 코어 수 (M1 Pro: 8~10코어. 6 정도가 발열/속도 균형이 좋습니다)
THREADS=6

# 다운로드 시작 전 요구하는 최소 여유 공간 (GB)
MIN_FREE_GB=20

# MACS3 유효 게놈 크기 (mm10)
GSIZE="mm"

# 결과 폴더 (자동)
FASTQ_DIR="$DATA_DIR/fastq"
TRIM_DIR="$DATA_DIR/trimmed"
BAM_DIR="$DATA_DIR/bam"
BW_DIR="$PROJECT_DIR/results/bigwig"
PEAK_DIR="$PROJECT_DIR/results/peaks"
CMP_DIR="$PROJECT_DIR/results/compare"
QC_DIR="$PROJECT_DIR/results/qc"
LOG_DIR="$PROJECT_DIR/logs"
SAMPLES="$PROJECT_DIR/samples.tsv"

# 결과 사본을 보낼 OneDrive 폴더 (09_sync_onedrive.sh 가 사용)
ONEDRIVE_DIR="/Users/katiemoon/Library/CloudStorage/OneDrive-MassGeneralBrighamIncorporated/Edge lab_One drive"
