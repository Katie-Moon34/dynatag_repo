#!/usr/bin/env bash
# ============================================================
#  12_hc_genes_tao.sh — Tao et al. 2021 기준으로 HC 유전자 목록 재현
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/12_hc_genes_tao.sh
#
#  왜: 기존 HC_genes_symbols.txt 는 기준이 기록돼 있지 않아 재현이 안 된다.
#      논문 STAR Methods 의 기준을 그대로 적용해 다시 만든다.
#
#  Tao 2021 기준 (DESeq2, P1 HC vs P1 SC):
#      baseMean > 50, RPKM > 1, fold change > 2 (log2FC > 1), padj < 0.01
#
#  입력 : data/author/GSM45193{46,47,48}_P1HC_RNAseq_*.genes.results.txt  (RSEM, n=3)
#         data/author/GSM45193{63,64,65}_P1SC_RNAseq_*.genes.results.txt  (RSEM, n=3)
#  출력 (results/differential/):
#      HC_genes_tao.tsv        gene_id, symbol, baseMean, log2FC, padj, FPKM_HC
#      HC_gene_TSS_tao.bed     그 유전자들의 TSS (Gencode vM25 에서 직접 — 심볼 매칭 손실 없음)
#      HC_genes_tao_symbols.txt
# ============================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"

OUT="$PROJECT_DIR/results/differential"; AUT="$DATA_DIR/author"; mkdir -p "$OUT" "$LOG_DIR"
GTF="$REF_DIR/gencode.vM25.annotation.gtf.gz"
BASEMEAN="${BASEMEAN:-50}"; MINFPKM="${MINFPKM:-1}"; LFC="${LFC:-1}"; PADJ="${PADJ:-0.01}"

# ---- 0. pydeseq2 (DESeq2 의 파이썬 구현) ------------------------------------
python3 -c "import pydeseq2" 2>/dev/null || {
  echo "== pydeseq2 설치 중 (1~2분)"
  pip install -q pydeseq2 2>&1 | tail -3
}

# ---- 1. Gencode vM25 (= GRCm38/mm10, 논문과 같은 어셈블리) --------------------
if [[ ! -s "$GTF" ]]; then
  echo "== Gencode vM25 주석 내려받는 중 (~30 MB)"
  curl -fL --retry 3 -o "$GTF" \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz"
fi

# ---- 2. DESeq2 + Tao 필터 ----------------------------------------------------
python3 - "$AUT" "$OUT" "$GTF" "$BASEMEAN" "$MINFPKM" "$LFC" "$PADJ" <<'EOF'
import sys, os, glob, gzip, warnings
import pandas as pd, numpy as np
warnings.filterwarnings("ignore")
aut, out, gtf, basemean, minfpkm, lfc, padj_cut = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])

def load(pattern, tag):
    d = {}
    files = sorted(glob.glob(os.path.join(aut, pattern)))
    assert files, "RSEM 파일 없음: " + pattern
    for i, f in enumerate(files, 1):
        t = pd.read_csv(f, sep="\t", index_col=0)
        d["%s_%d" % (tag, i)] = t
    return d, files

hc, f1 = load("*P1HC_RNAseq_*.genes.results.txt", "HC")
sc, f2 = load("*P1SC_RNAseq_*.genes.results.txt", "SC")
print("  RSEM 입력: HC %d개, SC %d개" % (len(hc), len(sc)))

counts = pd.DataFrame({k: v["expected_count"] for k, v in {**hc, **sc}.items()}).fillna(0)
counts = counts.round().astype(int)
fpkm   = pd.DataFrame({k: v["FPKM"] for k, v in {**hc, **sc}.items()}).fillna(0)
print("  유전자 %d개 x 샘플 %d개" % counts.shape)

meta = pd.DataFrame({"condition": ["HC"]*len(hc) + ["SC"]*len(sc)}, index=counts.columns)

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
dds = DeseqDataSet(counts=counts.T, metadata=meta, design="~condition", refit_cooks=True, quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["condition", "HC", "SC"], quiet=True)
st.summary()
res = st.results_df.copy()

res["FPKM_HC"] = fpkm[[c for c in fpkm.columns if c.startswith("HC")]].mean(axis=1)
res["FPKM_SC"] = fpkm[[c for c in fpkm.columns if c.startswith("SC")]].mean(axis=1)

# ---- Tao 2021 기준 ----
sel = res[(res.baseMean > basemean) & (res.FPKM_HC > minfpkm) &
          (res.log2FoldChange > lfc) & (res.padj < padj_cut)].copy()
sel = sel.sort_values("log2FoldChange", ascending=False)
print("\n  전체 %d -> baseMean>%g & FPKM>%g & log2FC>%g & padj<%g -> HC 유전자 %d개"
      % (len(res), basemean, minfpkm, lfc, padj_cut, len(sel)))
print("  (참고: 논문은 같은 기준으로 HC 유전자를 정의했고, 아래에서 TSS 를 뽑는다)")

# ---- Gencode 에서 gene_id -> symbol, TSS ----
sym, tss = {}, {}
op = gzip.open if gtf.endswith(".gz") else open
with op(gtf, "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if f[2] != "gene": continue
        attr = f[8]
        def get(k):
            i = attr.find(k + ' "')
            if i < 0: return None
            j = attr.find('"', i + len(k) + 2)
            return attr[i+len(k)+2:j]
        gid, gname = get("gene_id"), get("gene_name")
        if not gid: continue
        gid = gid.split(".")[0]            # 버전 번호 제거 (RSEM 과 Gencode 의 버전이 다름)
        sym[gid] = gname
        t = int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1
        tss[gid] = (f[0], t, f[6])

sel.index = [g.split(".")[0] for g in sel.index]   # RSEM 쪽도 버전 제거
sel["symbol"] = [sym.get(g, "") for g in sel.index]
cols = ["symbol", "baseMean", "log2FoldChange", "padj", "FPKM_HC", "FPKM_SC"]
sel[cols].to_csv(os.path.join(out, "HC_genes_tao.tsv"), sep="\t")

n_t = 0
with open(os.path.join(out, "HC_gene_TSS_tao.bed"), "w") as fh:
    for g in sel.index:
        if g not in tss: continue
        c, t, s = tss[g]
        fh.write("%s\t%d\t%d\t%s\t0\t%s\n" % (c, t, t+1, sym.get(g, g), s)); n_t += 1
with open(os.path.join(out, "HC_genes_tao_symbols.txt"), "w") as fh:
    for g in sel.index:
        if sym.get(g): fh.write(sym[g] + "\n")

print("  TSS 좌표를 찾은 유전자: %d / %d" % (n_t, len(sel)))
print("\n  상위 15개 (log2FC 순):")
print(sel[cols].head(15).to_string())

old = os.path.join(out, "HC_genes_symbols.txt")
if os.path.exists(old):
    o = {l.strip() for l in open(old) if l.strip()}
    n = {s for s in sel["symbol"] if s}
    print("\n  이전(기준 불명) 목록 %d개와 비교: 공통 %d, 새 목록에만 %d, 이전에만 %d"
          % (len(o), len(o & n), len(n - o), len(o - n)))
EOF

echo
echo "=========== 완료 ==========="
echo "HC 유전자    : results/differential/HC_genes_tao.tsv"
echo "TSS 좌표     : results/differential/HC_gene_TSS_tao.bed"
echo
echo "다음: bash scripts/11_tao_enhancers.sh  (이 목록을 자동으로 사용합니다)"
