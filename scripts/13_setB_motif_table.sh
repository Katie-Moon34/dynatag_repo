#!/usr/bin/env bash
# ============================================================
#  13_setB_motif_table.sh — Tao 기준 HC 인핸서 하나하나의 Sox2 / Tcf7l2 결합 모티프 수
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/13_setB_motif_table.sh
#
#  ---- 기준 감사 (2026-09-26) ----
#  대상 집합  : results/tao_enhancers/setB_marked_all.bed
#               = Tao 2021 기준 HC 유전자 인핸서 전체 (active + inactive/primed)
#               * "active+primed 합침"은 Claude 판단. 표에 cls 열이 있어 따로 볼 수 있음.
#  모티프 행렬: HOMER 라이브러리 (results/motifs/motifs/sox_tcf.motifs)
#               Sox2 = mES Sox2 ChIP-seq, TCFL2 = K562 TCF7L2 ChIP-seq, LEF1, Tcf7, Tcf3, Atoh1
#               * 논문들이 모티프 출처를 명시하지 않아 표준 도구 기본값 사용 (Claude 판단)
#               * TCF4(bHLH) 는 E2-2 (E-box) 이며 Wnt TCF7L2 가 아님 — 별도 열로 둠
#  모티프 탐색: HOMER annotatePeaks.pl -m -nmotifs (기본 log-odds 임계값, 도구 기본값)
#  ---------------------------------
#
#  결과 (results/tao_enhancers/):
#    setB_motif_table.tsv   인핸서별: 유전자, 거리, 분류, SC 열림(P1/P21), K4me1 P21, ATOH1 결합,
#                           Sox2 / Tcf7l2 / Lef1 / Tcf7 / Tcf3 / Atoh1(E-box) / Tcf4(bHLH) 모티프 수
#    setB_motif_summary.txt 집단별 Sox2·Tcf7l2 보유 비율 교차표
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"

OUT="$PROJECT_DIR/results/tao_enhancers"; MOTIFS="$PROJECT_DIR/results/motifs/motifs/sox_tcf.motifs"
LOG="$LOG_DIR/setB_motif_table.log"; : > "$LOG"
for f in "$OUT/setB_marked_all.bed" "$OUT/setB_table.tsv" "$MOTIFS"; do
  [[ -s "$f" ]] || { echo "!! 없음: $f  (11_tao_enhancers.sh 와 07_motifs.sh 를 먼저 실행)"; exit 1; }
done

echo "== HOMER: 인핸서 $(wc -l < "$OUT/setB_marked_all.bed" | tr -d ' ')개에서 모티프 수 세는 중 (몇 분)"
annotatePeaks.pl "$OUT/setB_marked_all.bed" mm10 -m "$MOTIFS" -nmotifs \
  > "$OUT/setB_marked_all.annot.tsv" 2>> "$LOG"
annotatePeaks.pl "$OUT/setB_marked_all.bed" mm10 -m "$MOTIFS" -mbed "$OUT/setB_motif_positions.bed" \
  > /dev/null 2>> "$LOG" || true

python3 - "$OUT" <<'EOF'
import sys, os, re, pandas as pd
out = sys.argv[1]
tab = pd.read_csv(os.path.join(out, "setB_table.tsv"), sep="\t")
tab = tab[tab.cls.isin(["active", "primed"])].reset_index(drop=True)
ann = pd.read_csv(os.path.join(out, "setB_marked_all.annot.tsv"), sep="\t")
ann = ann.rename(columns={ann.columns[0]: "PeakID"})

# 모티프 열 고르기 (HOMER 는 19번째 열부터 모티프 수)
mcols = [c for c in ann.columns if "/Homer" in c or "Distance From Peak" in c]
def pick(pattern, exclude=None):
    for c in mcols:
        if re.search(pattern, c, re.I) and not (exclude and re.search(exclude, c, re.I)): return c
    return None
col = {
    "Sox2":       pick(r"^Sox2\("),
    "Tcf7l2":     pick(r"^TCFL2\(|^Tcf7l2\("),
    "Lef1":       pick(r"^LEF1\("),
    "Tcf7":       pick(r"^Tcf7\("),
    "Tcf3":       pick(r"^Tcf3\("),
    "Atoh1_Ebox": pick(r"^Atoh1\("),
    "Tcf4_bHLH":  pick(r"^TCF4\(bHLH"),
}
missing = [k for k, v in col.items() if v is None]
if missing: print("  !! 모티프 열을 못 찾음:", missing)

# BED 이름(r0, r1, ...) 순서가 setB_table 의 marked 순서와 같음 — PeakID 로 조인
ann["idx"] = ann.PeakID.str.replace("r", "", regex=False).astype(int)
ann = ann.set_index("idx").sort_index()
for k, c in col.items():
    tab[k] = pd.to_numeric(ann[c], errors="coerce").fillna(0).astype(int).reindex(tab.index).values if c else 0

tab["Tcf_Lef_any"] = tab[["Tcf7l2", "Lef1", "Tcf7", "Tcf3"]].sum(axis=1)   # Wnt 계열 합계 (bHLH 제외)
tab["group"] = tab.apply(lambda r:
    "closed_P1SC" if not r.open_P1SC else ("openP1SC_closedP21" if not r.open_P21SC else "openP1SC_openP21"), axis=1)

cols = ["chrom","start","end","gene","dist","cls","open_P1HC","open_P1SC","open_P21SC","k4me1_P21SC","atoh1","group",
        "Sox2","Tcf7l2","Lef1","Tcf7","Tcf3","Tcf_Lef_any","Atoh1_Ebox","Tcf4_bHLH"]
tab[cols].to_csv(os.path.join(out, "setB_motif_table.tsv"), sep="\t", index=False)

# ---- 요약 교차표 ----
L = ["Tao 2021 기준 HC 인핸서 (active + primed) 별 Sox2 / Tcf7l2 결합 모티프", "n = %d" % len(tab), ""]
def row(name, d):
    n = len(d)
    if n == 0: return "  %-28s n=%5d" % (name, n)
    return ("  %-28s n=%5d | Sox2≥1 %5.1f%% | Tcf7l2≥1 %5.1f%% | Tcf/Lef≥1 %5.1f%% | 둘다(Sox2&Tcf/Lef) %5.1f%% | Atoh1 E-box≥1 %5.1f%%"
            % (name, n, 100*(d.Sox2>0).mean(), 100*(d.Tcf7l2>0).mean(), 100*(d.Tcf_Lef_any>0).mean(),
               100*((d.Sox2>0)&(d.Tcf_Lef_any>0)).mean(), 100*(d.Atoh1_Ebox>0).mean()))
L.append(row("전체", tab))
L.append(row("  active (K4me1+K27ac)", tab[tab.cls=="active"]))
L.append(row("  primed (K4me1 only)", tab[tab.cls=="primed"]))
L.append("")
L.append("P1 SC 에서의 상태별:")
L.append(row("  P1 SC 닫힘", tab[tab.group=="closed_P1SC"]))
L.append(row("  P1 SC 열림 → P21 닫힘", tab[tab.group=="openP1SC_closedP21"]))
L.append(row("  P1 SC 열림 → P21 유지", tab[tab.group=="openP1SC_openP21"]))
L.append("")
L.append("ATOH1 결합별 (E17 HC CUT&RUN):")
L.append(row("  ATOH1 결합", tab[tab.atoh1==True]))
L.append(row("  ATOH1 비결합", tab[tab.atoh1==False]))
L.append("")
L.append("모티프 수 평균 (인핸서당):")
for k in ["Sox2","Tcf7l2","Lef1","Tcf7","Tcf3","Atoh1_Ebox"]:
    L.append("  %-11s %.2f" % (k, tab[k].mean()))
L.append("")
L.append("* Tcf7l2 열 = HOMER TCFL2(HMG) 행렬 (ACWTCAAAGG), 엄격해서 빈도가 낮음. Tcf/Lef≥1 이 Wnt 계열 전체.")
L.append("* Tcf4_bHLH 는 E2-2 (E-box) 이며 Wnt 가 아님. 참고용.")
open(os.path.join(out, "setB_motif_summary.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
EOF

echo
echo "=========== 완료 ==========="
echo "인핸서별 표 : results/tao_enhancers/setB_motif_table.tsv   (엑셀로 열림)"
echo "요약        : results/tao_enhancers/setB_motif_summary.txt"
echo "모티프 위치 : results/tao_enhancers/setB_motif_positions.bed (IGV)"
