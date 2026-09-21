#!/usr/bin/env bash
# ============================================================
#  07_motifs.sh — Atoh1 인핸서(Eh1/Eh2/Eh3) 와 hair-cell 인핸서에서 Sox2 / Tcf-Lef 모티프 분석
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/07_motifs.sh
#  질문 1: P1 SC 에서 열려 있는 Atoh1 인핸서(Eh1, Eh2, Eh3)에 Sox2 / Tcf 결합 모티프가 있는가?
#  질문 2: hair-cell 인핸서(05단계 HC_enhancers)가 P21 SC 에서 열려 있는지 / H3K4me1 이 남아 있는지,
#          그리고 그 상태와 Sox2 / Tcf 모티프 유무가 어떻게 연관되는가?
#  결과 (results/motifs/):
#    atoh1/atoh1_elements.bed            Atoh1 프로모터 + Eh1/Eh2/Eh3 + 원거리 후보 (mm10, 논문 설명과 우리 피크로 정의)
#    atoh1/atoh1_elements_table.tsv      각 요소의 접근성(ATAC CPM)·H3K4me1·H3K27ac·피크 유무·모티프 수
#    atoh1/atoh1_motif_positions.bed     모티프 위치 (IGV 에서 열기)
#    atoh1/atoh1_elements.fa             서열 (직접 눈으로 확인용)
#    hc_enhancers/hc_enhancer_table.tsv  HC 인핸서별 P1/P21 상태 + 모티프
#    hc_enhancers/summary.txt            상태별 Sox2/Tcf 모티프 보유 비율 교차표
#    enrichment/*/knownResults.txt       HOMER known-motif 농축 (HC 인핸서 vs SC 인핸서 배경 등)
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
OUT="$PROJECT_DIR/results/motifs"; DIFF="$PROJECT_DIR/results/differential"; CONS="$PEAK_DIR/consensus"
mkdir -p "$OUT/atoh1" "$OUT/hc_enhancers" "$OUT/enrichment" "$OUT/motifs" "$LOG_DIR"
HOMER_GENOME="$CONDA_PREFIX/share/homer/data/genomes/mm10"
[[ -d "$HOMER_GENOME" ]] || { echo "HOMER mm10 이 없습니다. 00_setup.sh 를 다시 실행하세요."; exit 1; }
GENOME_FA="$HOMER_GENOME/genome.fa"
[[ -f "$GENOME_FA" ]] || GENOME_FA=$(ls "$HOMER_GENOME"/*.fa 2>/dev/null | head -1 || true)

# ---- 0. 모티프 세트 (HOMER 라이브러리에서) ------------------------------------------
MDIR="$CONDA_PREFIX/share/homer/motifs"
[[ -d "$MDIR" ]] || MDIR="$CONDA_PREFIX/share/homer/data/knownTFs/motifs"
: > "$OUT/motifs/sox_tcf.motifs"
for m in sox2 sox3 sox9 sox10 tcf3 tcf7 tcf7l2 lef1 tcf4 atoh1; do   # tcf4 = bHLH E2-2 (Wnt-TCF 아님, 참고용)
  f=$(ls "$MDIR"/$m.motif 2>/dev/null | head -1 || true)
  [[ -n "$f" ]] && cat "$f" >> "$OUT/motifs/sox_tcf.motifs" && echo "  motif: $(head -1 "$f" | cut -f2)"
done
[[ -s "$OUT/motifs/sox_tcf.motifs" ]] || { echo "HOMER 모티프 파일을 못 찾았습니다: $MDIR"; exit 1; }

# ---- 1. Atoh1 요소 정의 (mm10) --------------------------------------------------------
# Luo et al. 2022 PNAS: Eh1 = Atoh1 3' 2.1 kb 하류 ~1.5 kb / Eh2 = 1,027 bp 피크 / Eh3 = 761 bp 피크.
# 좌표는 우리 P1 SC ATAC 피크(consensus)로 정의 — 논문 SI Fig. S3F/S4 와 대조해 확인할 것.
# 원거리 후보는 Tao 2025 PNAS(long-range Atoh1 enhancers) 성격의 우리 데이터 피크.
cat > "$OUT/atoh1/atoh1_elements.bed" <<'EOF'
chr6	64728663	64730125	Atoh1_promoter
chr6	64733300	64735000	Eh1
chr6	64741375	64742404	Eh2
chr6	64764624	64765267	Eh3
chr6	64649795	64650157	distal_minus79kb
chr6	64822620	64824313	distal_plus94kb
chr6	64863481	64865862	distal_plus136kb
EOF

# 신호 (모든 bigWig), 피크 유무 (모든 consensus), 모티프 수
bws=$(ls "$BW_DIR"/*.cpm.bw); labels=$(for b in $bws; do basename "$b" .cpm.bw; done | tr '\n' ' ')
multiBigwigSummary BED-file --BED "$OUT/atoh1/atoh1_elements.bed" -b $bws --labels $labels -p "$THREADS" \
  -o "$OUT/atoh1/sig.npz" --outRawCounts "$OUT/atoh1/sig.tsv" > "$LOG_DIR/motifs.log" 2>&1
sed -i.bak "1s/[#']//g" "$OUT/atoh1/sig.tsv"; rm -f "$OUT/atoh1/sig.tsv.bak"
annotatePeaks.pl "$OUT/atoh1/atoh1_elements.bed" mm10 -m "$OUT/motifs/sox_tcf.motifs" -nmotifs \
  > "$OUT/atoh1/annot_motifs.tsv" 2>> "$LOG_DIR/motifs.log"
annotatePeaks.pl "$OUT/atoh1/atoh1_elements.bed" mm10 -m "$OUT/motifs/sox_tcf.motifs" -mbed "$OUT/atoh1/atoh1_motif_positions.bed" \
  > /dev/null 2>> "$LOG_DIR/motifs.log"
homerTools extract "$OUT/atoh1/atoh1_elements.bed" "$HOMER_GENOME" -fa > "$OUT/atoh1/atoh1_elements.fa" 2>> "$LOG_DIR/motifs.log" || true

# ---- 2. HC 인핸서 세트 ----------------------------------------------------------------------
HCE="$DIFF/HC_enhancers.bed"; [[ -s "$HCE" ]] || HCE="$CMP_DIR/atac_sets/P1_HC_specific.bed"
SCE="$DIFF/SC_enhancers.bed"; [[ -s "$SCE" ]] || SCE="$CMP_DIR/atac_sets/P1_SC_specific.bed"
echo "HC 인핸서 세트: $HCE ($(wc -l < "$HCE"))  /  SC 인핸서(배경): $SCE ($(wc -l < "$SCE"))"
cut -f1-3 "$HCE" | awk 'BEGIN{OFS="\t"}{print $0,"HCE_"NR}' > "$OUT/hc_enhancers/hc_enhancers.bed"
multiBigwigSummary BED-file --BED "$OUT/hc_enhancers/hc_enhancers.bed" -b $bws --labels $labels -p "$THREADS" \
  -o "$OUT/hc_enhancers/sig.npz" --outRawCounts "$OUT/hc_enhancers/sig.tsv" >> "$LOG_DIR/motifs.log" 2>&1
sed -i.bak "1s/[#']//g" "$OUT/hc_enhancers/sig.tsv"; rm -f "$OUT/hc_enhancers/sig.tsv.bak"
annotatePeaks.pl "$OUT/hc_enhancers/hc_enhancers.bed" mm10 -m "$OUT/motifs/sox_tcf.motifs" -nmotifs \
  > "$OUT/hc_enhancers/annot_motifs.tsv" 2>> "$LOG_DIR/motifs.log"

# 피크 유무 플래그 (요소/인핸서 × consensus 그룹)
for set in atoh1/atoh1_elements hc_enhancers/hc_enhancers; do
  b="$OUT/$set.bed"; flags="$OUT/$set.peakflags.tsv"
  { printf "chrom\tstart\tend\tname"; for c in "$CONS"/*.consensus.bed; do printf "\t in_%s" "$(basename "$c" .consensus.bed)"; done; echo; } > "$flags"
  cp "$b" "$OUT/tmp.bed"
  for c in "$CONS"/*.consensus.bed; do
    bedtools intersect -c -a "$OUT/tmp.bed" -b "$c" | awk 'BEGIN{OFS="\t"}{$NF=($NF>0?1:0); print}' > "$OUT/tmp2.bed"; mv "$OUT/tmp2.bed" "$OUT/tmp.bed"
  done
  cat "$OUT/tmp.bed" >> "$flags"; rm -f "$OUT/tmp.bed"
done

# ---- 3. 표 합치기 + 교차표 (python) -----------------------------------------------------------
python3 - "$OUT" <<'EOF'
import sys, pandas as pd, numpy as np, re
out = sys.argv[1]
def load(set_):
    d, base = set_.split("/")[0], set_.split("/")[-1]
    sig = pd.read_csv(f"{out}/{d}/sig.tsv", sep="\t"); sig.columns=[c.strip() for c in sig.columns]; sig=sig.rename(columns={"chr":"chrom"})
    fl  = pd.read_csv(f"{out}/{d}/{base}.peakflags.tsv", sep="\t"); fl.columns=[c.strip() for c in fl.columns]
    an  = pd.read_csv(f"{out}/{d}/annot_motifs.tsv", sep="\t"); an.columns=[c.strip() for c in an.columns]
    an = an.rename(columns={an.columns[0]:"name","Chr":"chrom","Start":"start1","End":"end"})
    mcols = list(an.columns[19:])
    sox = [c for c in mcols if re.match(r"(?i)sox", c)]; tcf = [c for c in mcols if re.match(r"(?i)(tcf|lef)", c) and "bHLH" not in c]; atoh=[c for c in mcols if re.match(r"(?i)atoh", c)]  # Wnt-TCF(HMG)만; TCF4(bHLH)=E2-2 제외
    an["Sox_motifs"]=an[sox].sum(axis=1) if sox else 0; an["Tcf_Lef_motifs"]=an[tcf].sum(axis=1) if tcf else 0; an["Atoh1_motifs"]=an[atoh].sum(axis=1) if atoh else 0
    an["Sox2_motifs"]=an[[c for c in mcols if c.lower().startswith("sox2")]].sum(axis=1) if any(c.lower().startswith("sox2") for c in mcols) else 0
    an = an[["name","Distance to TSS","Gene Name","Sox2_motifs","Sox_motifs","Tcf_Lef_motifs","Atoh1_motifs"]]
    t = fl.merge(sig, on=["chrom","start","end"], how="left").merge(an, on="name", how="left")
    return t
# Atoh1 요소
t = load("atoh1/atoh1_elements")
keep = ["name","chrom","start","end","Sox2_motifs","Sox_motifs","Tcf_Lef_motifs","Atoh1_motifs"] + [c for c in t.columns if c.startswith("in_")] + [c for c in t.columns if c.endswith("_1") or c.endswith("_2")]
t[keep].round(2).to_csv(f"{out}/atoh1/atoh1_elements_table.tsv", sep="\t", index=False)
print("\n== Atoh1 요소: 모티프 수 / 열림(피크) 여부")
show = ["name","Sox2_motifs","Sox_motifs","Tcf_Lef_motifs","Atoh1_motifs","in_P1HC_ATAC","in_P1SC_ATAC","in_P21cSC_ATAC","in_P1SC_H3K4me1","in_P21cSC_H3K4me1","in_P1SC_H3K27ac"]
print(t[[c for c in show if c in t.columns]].to_string(index=False))
print("\n== Atoh1 요소: 평균 CPM (ATAC / H3K4me1)")
cpm = ["name"]+[c for c in t.columns if re.search(r"ATAC|H3K4me1|H3K27ac", c) and not c.startswith("in_")]
print(t[cpm].round(2).to_string(index=False))
# HC 인핸서
h = load("hc_enhancers/hc_enhancers")
h["open_P21SC"] = np.where(h.get("in_P21cSC_ATAC",0)==1, "open_in_P21SC", "closed_in_P21SC")
h["K4me1_P21SC"] = np.where(h.get("in_P21cSC_H3K4me1",0)==1, "K4me1_retained", "K4me1_lost")
h["open_P1SC"] = np.where(h.get("in_P1SC_ATAC",0)==1, "open_in_P1SC", "closed_in_P1SC")
h["has_Sox2"]=(h.Sox2_motifs>0); h["has_Tcf"]=(h.Tcf_Lef_motifs>0); h["has_both"]=h.has_Sox2&h.has_Tcf
h.round(2).to_csv(f"{out}/hc_enhancers/hc_enhancer_table.tsv", sep="\t", index=False)
lines=[f"HC enhancers analysed: {len(h)}", f"with Sox2 motif: {h.has_Sox2.mean():.1%}   with Tcf/Lef motif: {h.has_Tcf.mean():.1%}   both: {h.has_both.mean():.1%}", ""]
for col in ["open_P1SC","open_P21SC","K4me1_P21SC"]:
    g = h.groupby(col).agg(n=("name","size"), Sox2=("has_Sox2","mean"), Tcf_Lef=("has_Tcf","mean"), both=("has_both","mean"))
    lines.append(f"-- by {col}"); lines.append(g.to_string(float_format=lambda x: f"{x:.1%}")); lines.append("")
g = h.groupby(["open_P21SC","K4me1_P21SC"]).agg(n=("name","size"), Sox2=("has_Sox2","mean"), Tcf_Lef=("has_Tcf","mean"))
lines.append("-- by P21 SC accessibility x H3K4me1"); lines.append(g.to_string(float_format=lambda x: f"{x:.1%}"))
open(f"{out}/hc_enhancers/summary.txt","w").write("\n".join(lines)); print("\n== HC 인핸서 요약\n"+"\n".join(lines))
# 농축 분석용 서브셋 BED
for lab,sub in [("open_in_P21SC",h[h.open_P21SC=="open_in_P21SC"]),("closed_in_P21SC",h[h.open_P21SC=="closed_in_P21SC"]),("K4me1_retained_P21SC",h[h.K4me1_P21SC=="K4me1_retained"]),("K4me1_lost_P21SC",h[h.K4me1_P21SC=="K4me1_lost"])]:
    sub[["chrom","start","end","name"]].to_csv(f"{out}/hc_enhancers/{lab}.bed", sep="\t", header=False, index=False)
EOF

# ---- 4. HOMER known-motif 농축 --------------------------------------------------------------
run_enrich() {  # name bed [bg]
  local name=$1 bed=$2 bg=${3:-}
  [[ -s "$bed" ]] || return 0
  local d="$OUT/enrichment/$name"; mkdir -p "$d"
  [[ -f "$d/knownResults.txt" ]] && { echo "  농축: $name — 이미 있음, 건너뜀"; return 0; }
  echo "  농축: $name ($(wc -l < "$bed") 영역)${bg:+ vs $(basename "$bg")}"
  findMotifsGenome.pl "$bed" mm10 "$d" -size given -nomotif -p "$THREADS" ${bg:+-bg "$bg"} > "$LOG_DIR/enrich_$name.log" 2>&1 || echo "    (실패 — $LOG_DIR/enrich_$name.log 확인)"
  [[ -f "$d/knownResults.txt" ]] && { echo "    top 8:"; head -9 "$d/knownResults.txt" | tail -8 | cut -f1,3,7 | sed 's/^/      /'; echo "    Sox/Tcf/Lef/Atoh1 순위:"; awk -F'\t' 'NR>1 && tolower($1)~/^(sox|tcf|lef|atoh)/{printf "      #%d %s p=%s target=%s bg=%s\n",NR-1,$1,$3,$7,$9}' "$d/knownResults.txt" | head -12; }
}
echo; echo "== HOMER known-motif 농축 (몇 분 걸림)"
run_enrich HC_enh_vs_genome  "$OUT/hc_enhancers/hc_enhancers.bed"
run_enrich HC_enh_vs_SC_enh  "$OUT/hc_enhancers/hc_enhancers.bed" "$SCE"
run_enrich HC_enh_openP21_vs_closedP21 "$OUT/hc_enhancers/open_in_P21SC.bed" "$OUT/hc_enhancers/closed_in_P21SC.bed"
run_enrich HC_enh_K4retained_vs_lost   "$OUT/hc_enhancers/K4me1_retained_P21SC.bed" "$OUT/hc_enhancers/K4me1_lost_P21SC.bed"

echo; echo "=========== 완료: $OUT ==========="
echo "IGV 에서 볼 것: results/bigwig/*.bw + $OUT/atoh1/atoh1_elements.bed + $OUT/atoh1/atoh1_motif_positions.bed  (chr6:64,720,000-64,770,000)"
