#!/usr/bin/env bash
# ============================================================
#  11_tao_enhancers.sh — Tao 2021 방식의 "hair-cell gene enhancer" (Set B) 재현 + 모티프 분석
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/11_tao_enhancers.sh
#
#  왜 필요한가:
#    05단계의 HC_enhancers.bed (Set A) 는 "HC 에서만 열린 영역"이라, 정의상 SC 에서 닫힌 곳입니다.
#    내 DynaTag(Sox2, b-catenin)는 supporting cell 에서 찍으므로 Set A 위에는 신호가 있을 이유가 없습니다.
#    Tao 2021 의 인핸서는 "HC 유전자 근처 + 히스톤 마크"로 정의돼 HC 와 SC 양쪽에서 열려 있고,
#    이것이 DynaTag 를 올려야 할 좌표입니다.
#
#  정의 (Tao 2021 STAR Methods 를 우리 데이터에 적용):
#    출발  : results/differential/atac_union_all.bed  (모든 ATAC 샘플 피크 합집합)
#    유전자: results/differential/HC_genes_symbols.txt (저자 RNA-seq 기반 HC 유전자)
#    거리  : HC 유전자 TSS 로부터 2~200 kb (2 kb 이내 = 프로모터로 보고 제외)
#    마크  : active   = H3K4me1 + H3K27ac 둘 다
#            primed   = H3K4me1 만  (논문의 'inactive')
#            unmarked = 둘 다 없음
#            * 주의: 우리가 가진 마크는 P1 SC 것입니다 (P1 HC CUT&RUN 은 include=no).
#              P1HC_H3K4me1 을 include=yes 로 바꾸고 02~03 을 다시 돌리면 아래 HC_MARKS=1 로 쓸 수 있습니다.
#
#  결과 (results/tao_enhancers/):
#    setB_active.bed / setB_primed.bed / setB_unmarked.bed / setB_all.bed
#    setB_table.tsv        영역별 유전자·거리·마크·ATAC 신호(P1HC/P1SC/P21SC)·P21 K4me1·모티프 수
#    setB_summary.txt      개수 교차표 (마크 x P21 상태, Set A 와의 겹침)
#    enrichment/*/knownResults.html   HOMER known-motif 농축
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"

DIFF="$PROJECT_DIR/results/differential"
CONS="$PEAK_DIR/consensus"
OUT="$PROJECT_DIR/results/tao_enhancers"
MOT="$PROJECT_DIR/results/motifs"
mkdir -p "$OUT/enrichment" "$LOG_DIR"
LOG="$LOG_DIR/tao_enhancers.log"; : > "$LOG"

MIN_KB="${MIN_KB:-2}"; MAX_KB="${MAX_KB:-200}"

for f in "$DIFF/atac_union_all.bed" "$DIFF/HC_genes_symbols.txt" "$REF_DIR/mm10_TSS.bed"; do
  [[ -s "$f" ]] || { echo "!! 필요한 파일이 없습니다: $f"; echo "   05_differential.sh 와 10_qc.sh 를 먼저 실행하세요."; exit 1; }
done

echo "=========== 11단계: Tao 방식 인핸서 (Set B) ==========="
echo "창 크기: TSS 로부터 ${MIN_KB}~${MAX_KB} kb"

# ---- 1. HC 유전자 TSS 창 안의 ATAC 피크 고르기 + 마크 분류 -----------------------------
python3 - "$DIFF" "$REF_DIR/mm10_TSS.bed" "$CONS" "$OUT" "$MIN_KB" "$MAX_KB" <<'EOF'
import sys, os, bisect
diff, tssf, cons, out, min_kb, max_kb = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])*1000, float(sys.argv[6])*1000

# Tao 기준으로 만든 TSS 파일이 있으면 그것을 쓴다 (12_hc_genes_tao.sh 결과).
# 없으면 예전 방식(심볼 목록 + UCSC refGene TSS)으로 되돌아간다.
tao_tss = os.path.join(diff, "HC_gene_TSS_tao.bed")
tss = {}                                   # chrom -> sorted [(pos, gene)]
if os.path.exists(tao_tss):
    GENE_SOURCE = "Tao 기준 (12_hc_genes_tao.sh: DESeq2 baseMean>50, FPKM>1, log2FC>1, padj<0.01)"
    genes = set()
    for l in open(tao_tss):
        f = l.rstrip("\n").split("\t")
        if len(f) < 4: continue
        tss.setdefault(f[0], []).append((int(f[1]), f[3])); genes.add(f[3])
else:
    GENE_SOURCE = "기존 HC_genes_symbols.txt (기준 미기록 — 12_hc_genes_tao.sh 를 먼저 돌리세요)"
    genes = {l.strip() for l in open(os.path.join(diff, "HC_genes_symbols.txt")) if l.strip()}
    for l in open(tssf):
        f = l.rstrip("\n").split("\t")
        if len(f) < 4 or f[3] not in genes: continue
        tss.setdefault(f[0], []).append((int(f[1]), f[3]))
print("  유전자 목록 출처: " + GENE_SOURCE)
for c in tss: tss[c].sort()
pos = {c: [p for p, _ in v] for c, v in tss.items()}
print("  HC 유전자 TSS: %d 개 (%d 유전자)" % (sum(len(v) for v in tss.values()), len(genes)))

def nearest(chrom, s, e):
    """창 조건을 만족하는 가장 가까운 HC 유전자 TSS. 반환 (거리, 유전자) 또는 None.
       2 kb 이내 TSS 가 하나라도 있으면 프로모터로 보고 제외한다."""
    if chrom not in pos: return None
    P, T = pos[chrom], tss[chrom]
    mid = (s + e) // 2
    i = bisect.bisect_left(P, mid)
    best = None
    for j in range(max(0, i - 40), min(len(P), i + 40)):
        p, g = T[j]
        d = 0 if s <= p <= e else min(abs(p - s), abs(p - e))
        if d < min_kb: return None            # 프로모터 근접 -> 제외
        if d <= max_kb and (best is None or d < best[0]): best = (d, g)
    return best

def load_bed(path):
    d = {}
    if not os.path.exists(path): return None
    for l in open(path):
        f = l.split("\t")
        if len(f) < 3: continue
        d.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    for c in d: d[c].sort()
    return d

def hit(idx, chrom, s, e):
    if idx is None or chrom not in idx: return False
    v = idx[chrom]
    i = bisect.bisect_right([a for a, _ in v], e)
    for j in range(max(0, i - 30), min(len(v), i + 2)):
        a, b = v[j]
        if a < e and s < b: return True
    return False

k4_hc  = load_bed(os.path.join(cons, "P1HC_H3K4me1.consensus.bed"))
atoh1b = load_bed(os.path.join(cons, "E17HC_ATOH1.consensus.bed"))
HC_MARKS = k4_hc is not None
k4  = load_bed(os.path.join(cons, "P1SC_H3K4me1.consensus.bed"))
k27 = load_bed(os.path.join(cons, "P1SC_H3K27ac.consensus.bed"))
k4_21 = load_bed(os.path.join(cons, "P21cSC_H3K4me1.consensus.bed"))
atac_hc = load_bed(os.path.join(cons, "P1HC_ATAC.consensus.bed"))
atac_sc = load_bed(os.path.join(cons, "P1SC_ATAC.consensus.bed"))
atac_21 = load_bed(os.path.join(cons, "P21cSC_ATAC.consensus.bed"))
setA = load_bed(os.path.join(diff, "HC_enhancers.bed"))

rows, n_in = [], 0
for l in open(os.path.join(diff, "atac_union_all.bed")):
    f = l.rstrip("\n").split("\t")
    if len(f) < 3: continue
    c, s, e = f[0], int(f[1]), int(f[2])
    nb = nearest(c, s, e)
    if nb is None: continue
    n_in += 1
    d, g = nb
    a, b = hit(k4, c, s, e), hit(k27, c, s, e)
    ahc = hit(k4_hc, c, s, e) if HC_MARKS else False
    mark = ahc if HC_MARKS else a          # Tao 는 HC 의 H3K4me1 로 정의 -> HC 데이터가 있으면 그걸 쓴다
    cls = "active" if (mark and b) else ("primed" if mark else ("k27only" if b else "unmarked"))
    rows.append(dict(chrom=c, start=s, end=e, gene=g, dist=int(d), cls=cls,
                     k4me1_P1HC=ahc, atoh1=hit(atoh1b, c, s, e),
                     k4me1_P1SC=a, k27ac_P1SC=b, k4me1_P21SC=hit(k4_21, c, s, e),
                     open_P1HC=hit(atac_hc, c, s, e), open_P1SC=hit(atac_sc, c, s, e),
                     open_P21SC=hit(atac_21, c, s, e), inSetA=hit(setA, c, s, e)))

cols = ["chrom","start","end","gene","dist","cls","k4me1_P1HC","atoh1","k4me1_P1SC","k27ac_P1SC","k4me1_P21SC",
        "open_P1HC","open_P1SC","open_P21SC","inSetA"]
with open(os.path.join(out, "setB_table.tsv"), "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows: fh.write("\t".join(str(r[c]) for c in cols) + "\n")

def write(name, sel):
    with open(os.path.join(out, name), "w") as fh:
        for i, r in enumerate(sel):
            fh.write("%s\t%d\t%d\t%s_%d\t.\t+\n" % (r["chrom"], r["start"], r["end"], r["cls"], i))
    return len(sel)

n_act = write("setB_active.bed",   [r for r in rows if r["cls"] == "active"])
n_pri = write("setB_primed.bed",   [r for r in rows if r["cls"] == "primed"])
n_unm = write("setB_unmarked.bed", [r for r in rows if r["cls"] == "unmarked"])
write("setB_all.bed", rows)
# 배경: 같은 창 안에 있지만 마크가 없는 영역 (접근성·위치를 맞춘 대조군)
print("  창 안 ATAC 피크: %d" % n_in)
print("  active %d / primed %d / k27only %d / unmarked %d"
      % (n_act, n_pri, sum(1 for r in rows if r["cls"] == "k27only"), n_unm))

# 요약
L = []
L.append("Set B — Tao 2021 방식 (HC 유전자 TSS %g~%g kb + 히스톤 마크)" % (min_kb/1000, max_kb/1000))
L.append("유전자 목록 출처: " + GENE_SOURCE)
L.append("ATAC union 중 창 안: %d" % n_in)
for c in ["active", "primed", "k27only", "unmarked"]:
    L.append("  %-9s %6d" % (c, sum(1 for r in rows if r["cls"] == c)))
L.append("")
L.append("active 인핸서의 상태 (n=%d)" % n_act)
act = [r for r in rows if r["cls"] == "active"]
def pct(n, d): return "%5.1f%%" % (100.0 * n / d) if d else "  n/a"
for lab, key in [("P1 HC 에서 열림", "open_P1HC"), ("P1 SC 에서 열림", "open_P1SC"),
                 ("P21 SC 에서 열림", "open_P21SC"), ("P21 SC H3K4me1 유지", "k4me1_P21SC"),
                 ("Set A (HC-특이) 에도 포함", "inSetA")]:
    n = sum(1 for r in act if r[key]); L.append("  %-26s %6d  %s" % (lab, n, pct(n, n_act)))
L.append("")
L.append("decommissioning 축 — active 중:")
d_lost = [r for r in act if not r["k4me1_P21SC"]]
d_keep = [r for r in act if r["k4me1_P21SC"]]
L.append("  P21 SC 에서 H3K4me1 소실 : %6d" % len(d_lost))
L.append("  P21 SC 에서 H3K4me1 유지 : %6d" % len(d_keep))
open(os.path.join(out, "setB_summary.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))

# ---- 핵심 세트: SC 에서 열려 있는 HC 인핸서 -------------------------------------------
# marked = HC 유전자 인핸서로 볼 수 있는 것 (active 또는 primed). 이 중 SC 에서 열린 것이 DynaTag 대상.
marked      = [r for r in rows if r["cls"] in ("active", "primed")]
openSC_P1   = [r for r in marked if r["open_P1SC"]]
closedSC_P1 = [r for r in marked if not r["open_P1SC"]]
openSC_P21  = [r for r in openSC_P1 if r["open_P21SC"]]
closedP21   = [r for r in openSC_P1 if not r["open_P21SC"]]

def dump(name, sel):
    with open(os.path.join(out, name), "w") as fh:
        for i, r in enumerate(sel):
            fh.write("%s\t%d\t%d\tr%d\t.\t+\n" % (r["chrom"], r["start"], r["end"], i))
    return len(sel)

dump("setB_marked_all.bed", marked)
dump("HCenh_openP1SC.bed", openSC_P1)
dump("HCenh_closedP1SC.bed", closedSC_P1)
dump("HCenh_openP1SC_openP21SC.bed", openSC_P21)
dump("HCenh_openP1SC_closedP21SC.bed", closedP21)
dump("HCenh_openP1SC_ATOH1bound.bed", [r for r in openSC_P1 if r["atoh1"]])
dump("HCenh_openP1SC_noATOH1.bed", [r for r in openSC_P1 if not r["atoh1"]])
dump("setB_active_K4lost_P21.bed", d_lost)
dump("setB_active_K4kept_P21.bed", d_keep)

# ---- ATOH1 결합으로 검증 --------------------------------------------------------------
L3 = ["", "== 마크 정의: %s" % ("P1 HC H3K4me1 (Tao 논문과 동일)" if HC_MARKS else "P1 SC H3K4me1 (HC 데이터 없음)"),
      "== ATOH1 결합 (E17 HC CUT&RUN, consensus %d peaks) 로 검증" % (sum(len(v) for v in atoh1b.values()) if atoh1b else 0)]
def frac(sel, key="atoh1"):
    n = sum(1 for r in sel if r[key]); return n, (100.0*n/len(sel) if sel else 0)
for lab, sel in [("HC 유전자 인핸서 전체", [r for r in rows if r["cls"] in ("active","primed")]),
                 ("  P1 SC 에서 열림", [r for r in rows if r["cls"] in ("active","primed") and r["open_P1SC"]]),
                 ("    P21 에 닫힘", [r for r in rows if r["cls"] in ("active","primed") and r["open_P1SC"] and not r["open_P21SC"]]),
                 ("    P21 에도 열림", [r for r in rows if r["cls"] in ("active","primed") and r["open_P1SC"] and r["open_P21SC"]]),
                 ("창 안 unmarked (대조)", [r for r in rows if r["cls"] == "unmarked"])]:
    n, p = frac(sel)
    L3.append("  %-22s n=%5d   ATOH1 결합 %5d  (%4.1f%%)" % (lab, len(sel), n, p))
open(os.path.join(out, "setB_summary.txt"), "a").write("\n".join(L3) + "\n")
print("\n".join(L3))

L2 = ["", "== 핵심 세트: SC 에서 열려 있는 HC 인핸서 (DynaTag 를 올릴 좌표)",
      "  HC 유전자 인핸서 (active + primed)      : %6d" % len(marked),
      "    P1 SC 에서 열림                        : %6d  %s" % (len(openSC_P1), pct(len(openSC_P1), len(marked))),
      "    P1 SC 에서 닫힘                        : %6d  %s" % (len(closedSC_P1), pct(len(closedSC_P1), len(marked))),
      "  P1 SC 에서 열린 것 중 (n=%d)" % len(openSC_P1),
      "    P21 SC 에서도 열림 (유지)              : %6d  %s" % (len(openSC_P21), pct(len(openSC_P21), len(openSC_P1))),
      "    P21 SC 에서 닫힘 (decommissioned)      : %6d  %s" % (len(closedP21), pct(len(closedP21), len(openSC_P1)))]
open(os.path.join(out, "setB_summary.txt"), "a").write("\n".join(L2) + "\n")
print("\n".join(L2))
EOF

# ---- 2. 영역별 Sox2 / Tcf 모티프 수 ---------------------------------------------------
MOTIFS="$MOT/motifs/sox_tcf.motifs"
if [[ -s "$MOTIFS" ]]; then
  echo; echo "== SC 에서 열린 HC 인핸서의 Sox2 / Tcf 모티프 수 세는 중"
  annotatePeaks.pl "$OUT/HCenh_openP1SC.bed" mm10 -m "$MOTIFS" -nmotifs > "$OUT/HCenh_openP1SC.annot.tsv" 2>> "$LOG"
  annotatePeaks.pl "$OUT/HCenh_openP1SC.bed" mm10 -m "$MOTIFS" -mbed "$OUT/HCenh_openP1SC_motif_positions.bed" \
    > /dev/null 2>> "$LOG" || true
else
  echo "(07_motifs.sh 를 먼저 돌리면 sox_tcf.motifs 가 생겨 모티프 수까지 셉니다)"
fi

# ---- 3. HOMER known-motif 농축 --------------------------------------------------------
run_enrich () {  # name bed [background_bed]
  local name="$1" bed="$2" bg="${3:-}"
  [[ -s "$bed" ]] || { echo "  ($name: 영역이 없어 건너뜀)"; return; }
  echo "  농축: $name  ($(wc -l < "$bed" | tr -d ' ') 영역)"
  findMotifsGenome.pl "$bed" mm10 "$OUT/enrichment/$name" -size given -nomotif -p "$THREADS" \
    ${bg:+-bg "$bg"} > "$LOG_DIR/enrich_$name.log" 2>&1 || echo "    (실패 — $LOG_DIR/enrich_$name.log 확인)"
}
echo; echo "== HOMER known-motif 농축 (몇 분 걸림)"
# 주 질문: SC 에서 열려 있는 HC 인핸서에 Sox2 / Tcf 가 얼마나 농축돼 있는가
run_enrich "HCenh_openP1SC_vs_genome"     "$OUT/HCenh_openP1SC.bed"
run_enrich "HCenh_openP1SC_vs_unmarked"   "$OUT/HCenh_openP1SC.bed"                 "$OUT/setB_unmarked.bed"
run_enrich "HCenh_openP1SC_vs_closedP1SC" "$OUT/HCenh_openP1SC.bed"                 "$OUT/HCenh_closedP1SC.bed"
# 성숙 축: P1 SC 에서 열렸다가 P21 에 닫히는 인핸서 vs 계속 열려 있는 인핸서
run_enrich "P21closed_vs_P21open"         "$OUT/HCenh_openP1SC_closedP21SC.bed"     "$OUT/HCenh_openP1SC_openP21SC.bed"
# 참고: Set A (HC-특이) 와의 대비
# ATOH1 이 실제로 붙은 인핸서 vs 안 붙은 인핸서
run_enrich "ATOH1bound_vs_noATOH1"        "$OUT/HCenh_openP1SC_ATOH1bound.bed"      "$OUT/HCenh_openP1SC_noATOH1.bed"
run_enrich "HCenh_openP1SC_vs_setA"       "$OUT/HCenh_openP1SC.bed"                 "$DIFF/HC_enhancers.bed"

echo
echo "=========== 완료: $OUT ==========="
echo "요약     : results/tao_enhancers/setB_summary.txt"
echo "영역 표  : results/tao_enhancers/setB_table.tsv"
echo "농축 결과: results/tao_enhancers/enrichment/*/knownResults.html (브라우저로 열기)"
echo
echo "내 DynaTag 데이터가 오면 HCenh_openP1SC.bed 위에 신호를 올리면 됩니다 (04/08단계와 같은 방식)."
