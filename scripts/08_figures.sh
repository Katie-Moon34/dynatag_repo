#!/usr/bin/env bash
# ============================================================
#  08_figures.sh — 발표/논문용 고해상도 그림 (PNG 300 dpi + PDF 벡터)
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/08_figures.sh
#  04·07 단계 결과를 다시 계산하지 않고 그림만 다시 그립니다 (1~3분).
#  결과: results/figures/
#    heatmap_*.png/.pdf, profile_*.png/.pdf, correlation.png/.pdf   (deeptools, 300 dpi)
#    motif_enrichment_<비교>.png/.pdf     HOMER known-motif 상위 20개 막대그래프
#    atoh1_elements_signal.png/.pdf       Atoh1 요소별 ATAC/H3K4me1 신호 + 모티프 수
#    hc_enhancer_motif_fraction.png/.pdf  P21 상태별 Sox2/Tcf 모티프 보유 비율
# ============================================================
set -euo pipefail
ulimit -n 10240 2>/dev/null || ulimit -n 4096 2>/dev/null || true
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
FIG="$PROJECT_DIR/results/figures"; MOT="$PROJECT_DIR/results/motifs"; mkdir -p "$FIG" "$LOG_DIR"
DPI=300

# ---- 1. deeptools 그림 다시 그리기 (행렬 재사용) ----------------------------------------
for m in "$CMP_DIR"/matrix_*.gz; do
  [[ -f "$m" ]] || continue
  set=$(basename "$m" .gz); set=${set#matrix_}
  echo "히트맵/프로파일: $set"
  for ext in png pdf; do
    plotHeatmap -m "$m" -o "$FIG/heatmap_$set.$ext" --dpi $DPI --colorMap Blues --heatmapHeight 12 \
      --refPointLabel "ATAC peak" --regionsLabel "$set" >> "$LOG_DIR/figures.log" 2>&1
  done
  # 프로파일은 deeptools 대신 matplotlib 로 (범례가 그래프와 겹치지 않게)
  plotProfile -m "$m" -o "$FIG/.tmp_profile.png" --perGroup --outFileNameData "$FIG/profile_$set.tab" >> "$LOG_DIR/figures.log" 2>&1
  rm -f "$FIG/.tmp_profile.png"
done
if [[ -f "$CMP_DIR/bw_summary.npz" ]]; then
  for ext in png pdf; do
    plotCorrelation -in "$CMP_DIR/bw_summary.npz" -c spearman -p heatmap --colorMap RdYlBu_r --plotNumbers \
      -o "$FIG/correlation.$ext" --plotFileFormat $ext >> "$LOG_DIR/figures.log" 2>&1
  done
fi

# ---- 2. HOMER 농축, Atoh1 요소, HC 인핸서 그림 (matplotlib) -------------------------------
python3 - "$MOT" "$FIG" "$DPI" <<'EOF'
import sys, os, glob, re, pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
mot, fig_dir, dpi = sys.argv[1], sys.argv[2], int(sys.argv[3])
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.edgecolor":"#9AA3AB","axes.labelcolor":"#1F2933","xtick.color":"#5F6B76","ytick.color":"#1F2933","pdf.fonttype":42})
INK, MUTED, GRID = "#1F2933", "#5F6B76", "#E3E7EA"
BASE, HILITE = "#8FB0CC", "#1C5D8C"   # 한 색조 두 단계: 일반 / 강조(Sox·Tcf·Atoh1)
def save(fig, name):
    for ext in ("png","pdf"): fig.savefig(f"{fig_dir}/{name}.{ext}", dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig); print(f"  저장: {name}.png / .pdf")

# 2a. HOMER known-motif 농축 상위 20
for kr in sorted(glob.glob(f"{mot}/enrichment/*/knownResults.txt")):
    name = os.path.basename(os.path.dirname(kr))
    df = pd.read_csv(kr, sep="\t"); df.columns = [c.strip() for c in df.columns]
    df["motif"] = df.iloc[:,0].str.split("/").str[0]
    df["logp"] = -df.iloc[:,3].astype(float)/np.log(10) if df.iloc[:,3].abs().max()>50 else -np.log10(df.iloc[:,2].astype(float).clip(lower=1e-300))
    pct = lambda s: s.astype(str).str.rstrip("%").astype(float)
    df["target"] = pct(df.iloc[:,6]); df["bg"] = pct(df.iloc[:,8])
    top = df.head(20).iloc[::-1]
    hi = top.motif.str.match(r"(?i)(sox|tcf|lef|atoh)")
    fig, axes = plt.subplots(1, 2, figsize=(9, 6), gridspec_kw={"width_ratios":[3,2]}, sharey=True)
    ax = axes[0]; y = np.arange(len(top))
    ax.barh(y, top.logp, color=np.where(hi, HILITE, BASE), height=0.7)
    ax.set_yticks(y); ax.set_yticklabels(top.motif); ax.set_xlabel("-log10 p-value (HOMER known motifs)")
    ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
    for yi, v in zip(y, top.logp): ax.text(v, yi, f" {v:.0f}", va="center", fontsize=7.5, color=MUTED)
    ax = axes[1]
    ax.barh(y-0.18, top.target, height=0.34, color=HILITE, label="target regions")
    ax.barh(y+0.18, top.bg,     height=0.34, color="#C9D3DB", label="background")
    ax.set_xlabel("% regions with motif"); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    fig.suptitle(f"Known-motif enrichment: {name.replace('_',' ')}", x=0.02, ha="left", fontsize=11, color=INK, fontweight="bold")
    fig.text(0.02, 0.945, "Dark bars = Sox / Tcf-Lef / Atoh1 family motifs", fontsize=8, color=MUTED)
    fig.tight_layout(rect=[0,0,1,0.93]); save(fig, f"motif_enrichment_{name}")

# 2b. Atoh1 요소: 신호 + 모티프
t = pd.read_csv(f"{mot}/atoh1/atoh1_elements_table.tsv", sep="\t")
order = ["Atoh1_promoter","Eh1","Eh2","Eh3","distal_minus79kb","distal_plus94kb","distal_plus136kb"]
ti = t.set_index("name"); t = ti.reindex([o for o in order if o in ti.index] + [o for o in ti.index if o not in order]).reset_index()
groups = {"P1 HC ATAC":[c for c in t.columns if c.startswith("P1HC_ATAC")], "P1 SC ATAC":[c for c in t.columns if c.startswith("P1SC_ATAC")],
          "P21 SC ATAC":[c for c in t.columns if c.startswith("P21cSC_ATAC")], "P1 SC H3K4me1":[c for c in t.columns if c.startswith("P1SC_H3K4me1")],
          "P21 SC H3K4me1":[c for c in t.columns if c.startswith("P21cSC_H3K4me1")], "P1 SC H3K27ac":[c for c in t.columns if c.startswith("P1SC_H3K27ac")]}
groups = {k:v for k,v in groups.items() if v}
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios":[3,2]})
ax = axes[0]; x = np.arange(len(t)); n = len(groups); w = 0.8/n
shades = ["#1C5D8C","#3B7BB0","#8FB0CC","#B85C38","#E0A080","#6B8E4E"][:n]
for i,(g,cols) in enumerate(groups.items()):
    ax.bar(x + (i-(n-1)/2)*w, t[cols].mean(axis=1), width=w*0.95, color=shades[i], label=g)
ax.set_xticks(x); ax.set_xticklabels(t.name.str.replace("distal_","").str.replace("Atoh1_",""), rotation=30, ha="right")
ax.set_ylabel("mean signal (CPM)"); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True); ax.legend(frameon=False, fontsize=7.5, ncol=2)
ax.set_title("Atoh1 regulatory elements — accessibility and histone marks", loc="left", fontsize=10, fontweight="bold", color=INK)
ax = axes[1]; mcols = [c for c in ["Sox2_motifs","Sox_motifs","Tcf_Lef_motifs","Atoh1_motifs"] if c in t.columns]
im = ax.imshow(t[mcols].values.astype(float), cmap="Blues", aspect="auto", vmin=0)
ax.set_xticks(range(len(mcols))); ax.set_xticklabels([c.replace("_motifs","").replace("_","/") for c in mcols], rotation=30, ha="right")
ax.set_yticks(range(len(t))); ax.set_yticklabels(t.name.str.replace("distal_","").str.replace("Atoh1_",""))
for (i,j),v in np.ndenumerate(t[mcols].values.astype(float)): ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8, color="white" if v>=3 else INK)
ax.set_title("Motif counts (HOMER)", loc="left", fontsize=10, fontweight="bold", color=INK)
for s in ax.spines.values(): s.set_visible(False)
fig.tight_layout(); save(fig, "atoh1_elements_signal")

# 2d. 프로파일 (deeptools 데이터 → matplotlib, 범례는 그래프 밖)
GRP_COLOR = {"P1HC_ATAC":"#0B3C5D", "P1SC_ATAC":"#2E7BAF", "P21cSC_ATAC":"#93C4E3", "P21uSC_ATAC":"#C6DEEF",
             "P1SC_H3K27ac":"#3C8D5A", "P1SC_H3K4me1":"#A8462A", "P6SC_H3K4me1":"#D98E04", "P21cSC_H3K4me1":"#EBBC8A",
             "P21uSC_H3K4me1":"#F3D9BE", "P1HC_H3K4me1":"#6B3020"}
for tab in sorted(glob.glob(f"{fig_dir}/profile_*.tab")):
    set_ = os.path.basename(tab)[len("profile_"):-len(".tab")]
    series = []
    for line in open(tab):
        f = line.rstrip("\n").split("\t")
        if len(f) < 3 or f[0] in ("bin labels", "bins", ""):
            continue
        vals = []
        ok = True
        for v in f[2:]:
            if v == "":
                continue
            try:
                vals.append(float(v))
            except ValueError:
                ok = False
                break
        if ok and vals:
            series.append((f[0], np.array(vals)))
    if not series:
        print(f"  (건너뜀: {os.path.basename(tab)} 에서 데이터를 못 읽음)")
        continue
    nb = len(series[0][1])
    x = np.linspace(-3, 3, nb)
    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    for name, y in series:
        grp = re.sub(r"_[12]$", "", name)
        col = GRP_COLOR.get(grp, "#8A949E")
        ls = "-" if name.endswith("_1") else (0, (5, 2))
        ax.plot(x, y[:nb], color=col, ls=ls, lw=1.8, label=name, solid_capstyle="round")
    ax.axvline(0, color=GRID, lw=0.9)
    ax.set_xlim(-3, 3); ax.set_xticks([-3, 0, 3]); ax.set_xticklabels(["-3 kb", "peak centre", "+3 kb"])
    ymax = max(y.max() for _, y in series)
    ax.set_ylim(0, ymax * 1.08)
    ax.set_ylabel("mean signal (CPM)")
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    pretty = set_.replace("P1_", "P1 ").replace("_", " ")
    ax.set_title(f"Signal over {pretty} ATAC peaks", loc="left", fontsize=11.5, fontweight="bold", color=INK)
    ax.legend(frameon=False, fontsize=8.5, loc="center left", bbox_to_anchor=(1.02, 0.5),
              title="solid = rep 1,  dashed = rep 2", title_fontsize=8, alignment="left")
    fig.tight_layout()
    save(fig, f"profile_{set_}")

# 2c. HC 인핸서: P21 상태별 모티프 보유 비율
h = pd.read_csv(f"{mot}/hc_enhancers/hc_enhancer_table.tsv", sep="\t")
fig, axes = plt.subplots(1, 3, figsize=(10, 3.4), sharey=True)
for ax, col, title in zip(axes, ["open_P1SC","open_P21SC","K4me1_P21SC"], ["Open in P1 SC?","Open in P21 SC?","H3K4me1 in P21 SC?"]):
    g = h.groupby(col)[["has_Sox2","has_Tcf","has_both"]].mean()*100; nn = h.groupby(col).size()
    x = np.arange(len(g)); w = 0.26
    for i,(m,lab,c) in enumerate([("has_Sox2","Sox2","#1C5D8C"),("has_Tcf","Tcf/Lef","#8FB0CC"),("has_both","both","#C9D3DB")]):
        ax.bar(x+(i-1)*w, g[m], width=w*0.95, color=c, label=lab)
        for xi,v in zip(x, g[m]): ax.text(xi+(i-1)*w, v+1, f"{v:.0f}", ha="center", fontsize=7, color=MUTED)
    ax.set_xticks(x); ax.set_xticklabels([f"{k.replace('_',' ')}\n(n={nn[k]:,})" for k in g.index], fontsize=8)
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold", color=INK); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
axes[0].set_ylabel("% of HC enhancers with motif"); axes[0].legend(frameon=False, fontsize=8)
fig.suptitle(f"Hair-cell enhancers (n={len(h):,}): Sox2 / Tcf-Lef motif occurrence by chromatin state", x=0.02, ha="left", fontsize=11, fontweight="bold", color=INK)
fig.tight_layout(rect=[0,0,1,0.92]); save(fig, "hc_enhancer_motif_fraction")
EOF
echo; echo "=========== 완료: $FIG ==========="
