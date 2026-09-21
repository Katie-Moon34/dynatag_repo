# hc_epigenetics — DynaTag(CUT&Tag) 피크 ↔ ATAC-seq 대조 파이프라인

Tao et al. 2021 *Dev Cell* (GEO **GSE150000**, BioProject PRJNA630758)의 P1 hair cell / supporting cell
ATAC-seq와 H3K4me1·H3K27ac CUT&RUN을 ENA에서 받아, 내 DynaTag 데이터(Sox2, β-catenin, 히스톤 마크)와
같은 방식으로 정렬·피크 콜링한 뒤 열린 크로마틴과 대조합니다.

## 폴더

```
hc_epigenetics/
├── config.sh          ← 경로·코어 수 설정 (SSD 사면 DATA_DIR 한 줄만 변경)
├── environment.yml    ← conda 환경 정의
├── samples.tsv        ← 샘플 시트 (include 열이 yes 인 것만 처리)
├── scripts/
│   ├── 00_setup.sh    소프트웨어 + mm10 참조 게놈 (한 번만)
│   ├── 01_download.sh ENA에서 FASTQ 다운로드
│   ├── 02_align.sh    트리밍 → bowtie2 → 필터 → bigWig
│   ├── 03_peaks.sh    MACS3 피크 콜링 + consensus
│   ├── 04_compare.sh  ATAC 대조 (겹침 표, 히트맵, annotation)
│   ├── 05_differential.sh  신호 강도(CPM) 기반 HC/SC-특이 영역 + HC 인핸서 후보
│   ├── 06_author_peaks.sh  저자 피크(GEO) 다운로드 → 재분석과 겹침 확인
│   ├── 07_motifs.sh   Atoh1 Eh1/Eh2/Eh3 + HC 인핸서에서 Sox2/Tcf 모티프, P21 SC 상태
│   ├── 08_figures.sh  발표·논문용 그림 (PNG 300 dpi + PDF 벡터)
│   ├── 09_sync_onedrive.sh  결과만 OneDrive 로 복사
│   ├── 10_qc.sh       라이브러리 품질 (TSS 농축, FRiP, 단편 길이)
│   └── 11_tao_enhancers.sh  Tao 2021 방식 HC 유전자 인핸서(Set B) + SC 에서 열린 것의 모티프 농축
├── data/              (자동 생성) fastq/ trimmed/ bam/ ref/  ← 큰 파일
├── results/           (자동 생성) bigwig/ peaks/ compare/ qc/
└── logs/
```

## 실행 순서 (Terminal)

```bash
cd ~/Documents/hc_epigenetics
bash scripts/00_setup.sh      # 10~40분. Rosetta 확인 → conda env 'hc_epi' → mm10 인덱스
bash scripts/01_download.sh   # ~16 GB. 끊기면 다시 실행하면 이어받음
bash scripts/02_align.sh      # 샘플당 10~40분. 밤에 돌려두세요
bash scripts/03_peaks.sh
bash scripts/04_compare.sh
bash scripts/05_differential.sh   # 5~10분
bash scripts/06_author_peaks.sh   # 109 MB 다운로드 + 1~2분
bash scripts/07_motifs.sh         # 10~20분 (HOMER 농축)
bash scripts/08_figures.sh        # 3~5분, results/figures/ 에 PNG 300 dpi + PDF
bash scripts/09_sync_onedrive.sh  # 결과를 OneDrive 로 복사 (bigWig 제외, 약 300 MB)
bash scripts/10_qc.sh             # 라이브러리 QC
bash scripts/11_tao_enhancers.sh  # Set B (HC 유전자 인핸서) + SC 에서 열린 것의 Sox2/Tcf 농축
```

## OneDrive 로 결과 보내기 (09단계)

`config.sh` 의 `ONEDRIVE_DIR` 가 목적지이고, 그 아래 `hc_epigenetics/` 폴더에
`results/`, `scripts/`, `config.sh`, `samples.tsv`, `README.md`, `*.pptx` 가 복사됩니다.
원본(Documents)은 그대로 두고 사본만 만드는 방식이라, 분석 도중 OneDrive 동기화가
파일을 붙잡아 스크립트가 실패하는 문제가 없습니다.

```bash
bash scripts/09_sync_onedrive.sh --dry-run      # 뭐가 복사될지만 확인
bash scripts/09_sync_onedrive.sh                # 복사 (바뀐 파일만)
bash scripts/09_sync_onedrive.sh --with-bigwig  # bigWig(1.1 GB)까지 포함
bash scripts/09_sync_onedrive.sh --mirror       # OneDrive 쪽에만 남은 옛 파일 삭제
```

기본 제외: `results/bigwig` (1.1 GB, IGV 전용이고 재생성이 쉬움), deeptools 중간 파일
(`matrix_*.gz`, `*.npz`), 임시 파일. `data/` (FASTQ·BAM)는 애초에 대상이 아닙니다.
OneDrive 가 "공간 절약" 모드면 복사본이 클라우드에만 남을 수 있으니, 그대로 열어야 하면
해당 폴더에서 우클릭 → "항상 이 장치에 유지"를 켜 두세요.

## 5~7단계 결과 읽는 법

- `results/differential/summary.txt`: 신호 기반 HC-특이/SC-특이/공통 개수, P1→P21 닫힘/유지 개수, HC 인핸서(원거리) 개수.
- `results/author_peaks/overlap_matrix.tsv`: 저자 피크가 우리 consensus 와 겹치는 비율. 같은 실험끼리 0.6 이상이면 재현된 것.
- `results/motifs/atoh1/atoh1_elements_table.tsv`: Atoh1 promoter·Eh1·Eh2·Eh3 각각의 ATAC/H3K4me1 신호, 피크 유무, Sox2·Tcf·Atoh1 모티프 수.
  `atoh1_motif_positions.bed` 를 IGV 에 올리면 모티프가 인핸서 안 어디에 있는지 보입니다.
- `results/motifs/hc_enhancers/summary.txt`: HC 인핸서를 "P21 SC 에서 열림/닫힘", "H3K4me1 유지/소실"로 나눠 각 군의 Sox2·Tcf 모티프 보유 비율.
- `results/motifs/enrichment/*/knownResults.html`: 브라우저로 열면 HOMER 농축 표.
- Atoh1 요소 좌표는 Luo et al. 2022 PNAS 의 설명과 우리 P1 SC ATAC 피크로 정의했으므로, 논문 SI Fig. S3F/S4 와 한 번 대조하세요.

각 단계는 끝난 샘플을 건너뛰므로 여러 번 실행해도 안전합니다.
노트북을 닫으면 멈추니, 긴 단계는 `caffeinate -i bash scripts/02_align.sh` 로 실행하면 잠들지 않습니다.

## 내 DynaTag 데이터 넣기

1. FASTQ를 `data/fastq/local/` 에 복사합니다 (paired-end, R1/R2).
2. `samples.tsv` 의 `MY_...` 행에서 파일명을 실제 이름으로 고치고 `include` 를 `yes` 로 바꿉니다.
   - `assay`: `TF`(Sox2, β-catenin 같은 전사인자), `histone`, `control`(IgG)
   - `peak_mode`: `narrow`(TF, H3K27ac, H3K4me3) / `broad`(H3K4me1, H3K27me3, H3K36me3)
   - `control`: IgG 샘플의 sample_id. 없으면 `-`
   - 리플리케이트는 `group` 을 같게 두면 consensus 로 합쳐집니다.
3. `bash scripts/02_align.sh` 부터 다시 실행하면 새 샘플만 처리됩니다.

## ATAC과 어떻게 대조하나 (04_compare.sh 가 하는 일)

- **열린/닫힌 분리**: 내 Sox2/β-catenin 피크 중 ATAC 피크와 겹치는 것(`*.in_ATAC.bed`)과 안 겹치는 것(`*.not_in_ATAC.bed`).
  TF 피크는 대부분 열린 크로마틴에 있어야 정상이고, 그렇지 않은 피크는 항체/배경 문제를 의심합니다.
- **세포형 특이성**: P1 HC-특이 ATAC 피크 vs SC-특이 ATAC 피크 위에서 내 신호가 어느 쪽에 더 강한지
  (`heatmap_P1_HC_specific.png`, `heatmap_P1_SC_specific.png`).
  예: SC에서 Sox2가 HC-특이 열린 영역에도 붙어 있으면 "primed" 인핸서 후보.
- **무작위 대비 농축**: `overlap_summary.tsv` 의 `enrichment` = 실제 겹침 비율 / 게놈 무작위 셔플 겹침 비율.
- **성숙 과정**: `SC_open_P1_closed_P21.bed` = P1 SC에서 열려 있다가 P21에 닫히는 영역 (논문의 enhancer decommissioning).
  여기에 Tao의 H3K4me1(P1→P6→P21) 신호와 내 마크를 같이 올려 보면 됩니다.
- IGV에서 `results/bigwig/*.cpm.bw` 와 `results/peaks/consensus/*.bed` 를 함께 열어 눈으로 확인하세요.

## 주의

- Apple Silicon: bioconda 툴 다수가 ARM 빌드가 없어 환경을 Intel(osx-64)로 만들고 Rosetta로 실행합니다. 정상입니다.
- 게놈은 mm10 (논문과 동일). mm39로 바꾸려면 config.sh 의 REF 경로와 00_setup.sh 의 다운로드 URL 을 바꿔야 합니다.
- 중복 리드는 모든 샘플에서 제거합니다. CUT&Tag 히스톤 마크는 중복을 남기는 경우도 있으니 필요하면
  02_align.sh 의 `samtools markdup -r` 에서 `-r` 을 빼세요.
- 공개 CUT&RUN 데이터에는 IgG 대조군이 없어 control 없이 피크를 부릅니다.
