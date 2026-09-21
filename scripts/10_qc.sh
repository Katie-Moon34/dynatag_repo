#!/usr/bin/env bash
# ============================================================
#  10_qc.sh — ATAC 라이브러리 품질 진단 (우리 코드 문제인가, 원본 데이터 문제인가)
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/10_qc.sh
#
#  하는 것 (전부 이미 만들어둔 BAM/bigWig/peak 를 재사용 — 재정렬 없음):
#   1) 샘플 시트 ↔ SRR ↔ GSM 매핑 표 (라벨 뒤섞임 눈으로 확인)
#   2) 단편 길이 분포 — 뉴클레오솜 사다리가 보이는지 (진짜 ATAC 인지)
#   3) TSS enrichment score — ATAC 품질의 표준 단일 지표 (ENCODE: 마우스 ≥5 통과, ≥7 양호)
#   4) FRiP — 피크 안에 들어간 read 비율 (ATAC: ≥0.2 양호, ≥0.3 우수)
#   5) 중복/손실률, 정렬률, 피크 수를 한 표로
#  결과: results/qc_deep/  (표 tsv + 그림 png/pdf) 와 화면 요약
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
QD="$PROJECT_DIR/results/qc_deep"; mkdir -p "$QD" "$LOG_DIR"
LOG="$LOG_DIR/qc_deep.log"; : > "$LOG"

ATAC=$(awk -F'\t' 'NR>1 && $8=="yes" && $3=="ATAC"{print $1}' "$SAMPLES")
echo "진단 대상 ATAC 샘플: $(echo $ATAC | tr '\n' ' ')"
echo

# ---- 1. 샘플 시트 ↔ SRR ↔ GSM --------------------------------------------------
echo "===== 1. 샘플 매핑 확인 (sample_id / FASTQ 의 SRR / GEO 의 GSM·제목) ====="
awk -F'\t' 'NR>1 && $8=="yes"{
  split($5,a,"/"); srr=a[length(a)]; sub(/_1.fastq.gz/,"",srr);
  printf "  %-18s %-14s %s\n", $1, srr, $9 }' "$SAMPLES" | tee "$QD/sample_mapping.txt"
echo "  → sample_id 의 세포종류·나이가 맨 오른쪽 GSM 설명과 일치하는지 눈으로 확인하세요."
echo

# ---- 2. 단편 길이 분포 -----------------------------------------------------------
echo "===== 2. 단편 길이 분포 (뉴클레오솜 사다리) ====="
bams=""; labels=""
for s in $ATAC; do b="$BAM_DIR/$s.filt.bam"; [[ -f "$b" ]] && { bams="$bams $b"; labels="$labels $s"; }; done
if [[ -n "$bams" ]]; then
  bamPEFragmentSize -b $bams --samplesLabel $labels -p "$THREADS" \
    --histogram "$QD/fragment_sizes.png" --maxFragmentLength 800 \
    --plotTitle "ATAC fragment size distribution" \
    --table "$QD/fragment_sizes.tsv" --outRawFragmentLengths "$QD/fragment_lengths_raw.tsv" >> "$LOG" 2>&1
  echo "  저장: $QD/fragment_sizes.png"
  python3 - "$QD" <<'EOF'
import sys, pandas as pd, numpy as np
qd = sys.argv[1]
try:
    d = pd.read_csv(f"{qd}/fragment_lengths_raw.tsv", sep="\t", comment="#")
    d.columns = [c.strip() for c in d.columns]
    col_s = [c for c in d.columns if "ample" in c or "Sample" in c]
    key = col_s[0] if col_s else d.columns[-1]
    sz  = [c for c in d.columns if c.lower() in ("size","length")][0]
    occ = [c for c in d.columns if c.lower() in ("occurrences","count")][0]
    print(f"\n  {'sample':<18}{'<100bp':>9}{'180-250':>9}{'310-400':>9}   해석")
    for s, g in d.groupby(key):
        tot = g[occ].sum()
        f = lambda lo, hi: g.loc[(g[sz] >= lo) & (g[sz] < hi), occ].sum() / tot * 100
        nfr, mono, di = f(0, 100), f(180, 250), f(310, 400)
        verdict = "사다리 뚜렷 (정상 ATAC)" if (nfr > 15 and mono > 8) else ("사다리 약함 — 확인 필요" if mono > 4 else "!! 사다리 없음 — 라이브러리/라벨 의심")
        print(f"  {str(s):<18}{nfr:>8.1f}%{mono:>8.1f}%{di:>8.1f}%   {verdict}")
except Exception as e:
    print(f"  (단편 길이 표를 읽지 못했습니다: {e} — 그림 {qd}/fragment_sizes.png 을 직접 보세요)")
EOF
else echo "  !! ATAC BAM 을 찾지 못했습니다."; fi
echo

# ---- 3. TSS enrichment ------------------------------------------------------------
echo "===== 3. TSS enrichment score ====="
TSS="$REF_DIR/mm10_TSS.bed"
if [[ ! -s "$TSS" ]]; then
  echo "  mm10 TSS 목록 만드는 중 (UCSC refGene)..."
  curl -sL -o "$REF_DIR/refGene.txt.gz" https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz
  gunzip -c "$REF_DIR/refGene.txt.gz" | awk 'BEGIN{OFS="\t"}
    $3 ~ /^chr([0-9]+|X|Y)$/ { tss = ($4=="+") ? $5 : $6; print $3, tss, tss+1, $13, 0, $4 }' \
    | sort -k1,1 -k2,2n -u > "$TSS"
fi
echo "  TSS 수: $(wc -l < "$TSS" | tr -d ' ')"
bws=""; labs=""
for s in $ATAC; do w="$BW_DIR/$s.cpm.bw"; [[ -f "$w" ]] && { bws="$bws $w"; labs="$labs $s"; }; done
computeMatrix reference-point --referencePoint TSS -b 2000 -a 2000 --binSize 50 -p "$THREADS" \
  -R "$TSS" -S $bws --samplesLabel $labs --missingDataAsZero \
  -o "$QD/tss_matrix.gz" >> "$LOG" 2>&1
plotProfile -m "$QD/tss_matrix.gz" -o "$QD/tss_profile.png" --perGroup --dpi 200 \
  --outFileNameData "$QD/tss_profile.tab" >> "$LOG" 2>&1
python3 - "$QD" <<'EOF'
import sys, numpy as np
qd = sys.argv[1]
rows = []
for line in open(f"{qd}/tss_profile.tab"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 3 or f[0] in ("bin labels", "bins", ""): continue
    v = [float(x) for x in f[2:] if x != ""]
    if v: rows.append((f[0], np.array(v)))
print(f"\n  {'sample':<18}{'TSS score':>11}   판정 (ENCODE 마우스 기준)")
out = []
for n, v in rows:
    nb = len(v); c = v[nb//2-2:nb//2+3].mean(); fl = np.r_[v[:6], v[-6:]].mean()
    s = c/fl if fl > 0 else 0
    verdict = "우수" if s >= 7 else ("통과" if s >= 5 else ("경계 — 주의" if s >= 3 else "!! 불합격 수준"))
    print(f"  {n:<18}{s:>11.2f}   {verdict}")
    out.append((n, s))
open(f"{qd}/tss_scores.tsv","w").write("sample\tTSS_enrichment\n" + "".join(f"{n}\t{s:.3f}\n" for n,s in out))
EOF
echo "  그림: $QD/tss_profile.png"
echo

# ---- 4. FRiP ---------------------------------------------------------------------
echo "===== 4. FRiP (피크 안 read 비율) ====="
printf "sample\ttotal_reads\treads_in_peaks\tFRiP\tn_peaks\n" > "$QD/frip.tsv"
printf "  %-18s%12s%12s%9s   %s\n" "sample" "total" "in peaks" "FRiP" "판정 (ATAC)"
for s in $ATAC; do
  b="$BAM_DIR/$s.filt.bam"; p="$PEAK_DIR/$s/${s}_peaks.narrowPeak"
  [[ -f "$b" && -f "$p" ]] || continue
  tot=$(samtools view -c "$b"); inp=$(samtools view -c -L "$p" "$b"); np=$(wc -l < "$p" | tr -d ' ')
  frip=$(awk -v a=$inp -v b=$tot 'BEGIN{printf "%.3f", (b?a/b:0)}')
  v=$(awk -v f=$frip 'BEGIN{print (f>=0.3)?"우수":((f>=0.2)?"양호":((f>=0.1)?"경계":"!! 낮음"))}')
  printf "  %-18s%12d%12d%9s   %s\n" "$s" "$tot" "$inp" "$frip" "$v"
  printf "%s\t%d\t%d\t%s\t%s\n" "$s" "$tot" "$inp" "$frip" "$np" >> "$QD/frip.tsv"
done
echo

# ---- 5. 종합표 --------------------------------------------------------------------
echo "===== 5. 종합 ====="
python3 - "$PROJECT_DIR" "$QD" <<'EOF'
import sys, os, glob, re
proj, qd = sys.argv[1], sys.argv[2]
def read_tsv(p, key=0):
    d = {}
    if not os.path.exists(p): return d
    with open(p) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t"); d[f[key]] = dict(zip(hdr, f))
    return d
frip = read_tsv(f"{qd}/frip.tsv"); tss = read_tsv(f"{qd}/tss_scores.tsv")
print(f"  {'sample':<18}{'align%':>8}{'raw pairs':>12}{'kept':>12}{'loss%':>8}{'TSS':>7}{'FRiP':>7}{'peaks':>9}")
rows = []
for cf in sorted(glob.glob(f"{proj}/results/qc/*.counts.tsv")):
    s = os.path.basename(cf).replace(".counts.tsv", "")
    if s not in frip: continue
    last = open(cf).read().strip().split("\n")[-1].split("\t")
    raw, dedup, filt = int(last[1]), int(last[2]), int(last[3])
    ar = ""
    bt = f"{proj}/results/qc/{s}.bowtie2.txt"
    if os.path.exists(bt):
        m = re.search(r"([\d.]+)% overall alignment rate", open(bt).read())
        ar = m.group(1) if m else ""
    loss = 100 * (1 - dedup / (raw * 2)) if raw else 0
    t = float(tss.get(s, {}).get("TSS_enrichment", 0)); fr = float(frip[s]["FRiP"]); npk = frip[s]["n_peaks"]
    print(f"  {s:<18}{ar:>8}{raw:>12,}{filt:>12,}{loss:>7.0f}%{t:>7.1f}{fr:>7.3f}{int(npk):>9,}")
    rows.append((s, t, fr))
print("\n  판정 요령:")
print("   · TSS ≥5 이고 FRiP ≥0.2 → 라이브러리 정상. 리플리케이트 간 상관이 낮아도 '생물학적/기술적 편차'로 해석.")
print("   · TSS <3 또는 FRiP <0.1 → 그 샘플은 품질 문제. 가중치를 낮추거나 제외 검토.")
print("   · 두 리플리케이트의 TSS·FRiP 는 비슷한데 상관만 낮다 → 세포 순도(FACS) 차이 가능성.")
fail = [s for s, t, f in rows if t < 3 or f <= 0.10]
warn = [s for s, t, f in rows if s not in fail and (t < 5 or f < 0.20)]
print(f"\n  ⇒ 품질 미달 (제외 검토) : {', '.join(fail) if fail else '없음'}")
print(f"  ⇒ 주의 (가중치 낮춤)   : {', '.join(warn) if warn else '없음'}")
EOF

# ---- 6. 05단계(신호 기반) 정의로 프로파일 다시 그리기 -------------------------------
echo "===== 6. 정의를 바꾸면 이상 현상이 사라지는가 (결정적 확인) ====="
DIFF="$PROJECT_DIR/results/differential"
if [[ -s "$DIFF/HC_specific.bed" && -s "$DIFF/SC_specific.bed" ]]; then
  allbw=$(ls "$BW_DIR"/*.cpm.bw); alllab=$(for b in $allbw; do basename "$b" .cpm.bw; done | tr '\n' ' ')
  for set in HC_specific SC_specific; do
    echo "  계산 중: $set ($(wc -l < "$DIFF/$set.bed" | tr -d ' ') 영역)"
    computeMatrix reference-point --referencePoint center -b 3000 -a 3000 --binSize 50 -p "$THREADS" \
      -R "$DIFF/$set.bed" -S $allbw --samplesLabel $alllab --skipZeros \
      -o "$QD/matrix_$set.gz" >> "$LOG" 2>&1
    plotProfile -m "$QD/matrix_$set.gz" -o "$QD/.tmp.png" --perGroup \
      --outFileNameData "$QD/profile_$set.tab" >> "$LOG" 2>&1
    rm -f "$QD/.tmp.png"
  done
  python3 - "$QD" <<'PYEOF'
import sys, numpy as np, os
qd = sys.argv[1]
for set_ in ["HC_specific","SC_specific"]:
    p = f"{qd}/profile_{set_}.tab"
    if not os.path.exists(p): continue
    rows = []
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) < 3 or f[0] in ("bin labels","bins",""): continue
        v = [float(x) for x in f[2:] if x != ""]
        if v: rows.append((f[0], np.array(v)))
    atac = [(n,v) for n,v in rows if "ATAC" in n]
    print(f"\n  -- {set_} (05단계 정의) : ATAC 샘플 봉우리/배경 비율")
    print(f"     {'sample':<20}{'peak':>8}{'bg':>7}{'peak/bg':>9}")
    for n,v in sorted(atac, key=lambda r: -r[1][len(r[1])//2]):
        nb=len(v); pk=v[nb//2-2:nb//2+3].mean(); bg=np.r_[v[:6],v[-6:]].mean()
        print(f"     {n:<20}{pk:>8.2f}{bg:>7.2f}{bg and pk/bg or 0:>9.2f}")
print("\n  ⇒ HC_specific 에서 P1HC 두 개가 맨 위, SC_specific 에서 P1SC 두 개가 맨 위면")
print("     04단계 그림의 이상 현상은 '정의 방식' 때문이었던 것이고 데이터는 정상입니다.")
PYEOF
else
  echo "  (05_differential.sh 결과가 없습니다 — 먼저 그것부터 실행하세요)"
fi

echo
echo "=========== 완료: $QD ==========="
echo "볼 것: fragment_sizes.png (사다리), tss_profile.png (TSS 봉우리), frip.tsv, tss_scores.tsv"
