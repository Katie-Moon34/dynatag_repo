#!/usr/bin/env bash
# ============================================================
#  09_sync_onedrive.sh — 결과만 OneDrive 로 복사 (원본은 Documents 에 그대로 둡니다)
# ------------------------------------------------------------
#  bash ~/Documents/hc_epigenetics/scripts/09_sync_onedrive.sh               # 복사
#  bash ~/Documents/hc_epigenetics/scripts/09_sync_onedrive.sh --dry-run     # 뭐가 복사될지만 확인
#  bash ~/Documents/hc_epigenetics/scripts/09_sync_onedrive.sh --with-bigwig # bigWig(1.1 GB)까지 포함
#  bash ~/Documents/hc_epigenetics/scripts/09_sync_onedrive.sh --mirror      # OneDrive 쪽에만 남은 파일 삭제
#
#  보내는 것 : results/ (피크·표·그림·모티프·QC) + config.sh, samples.tsv, environment.yml,
#              README.md, scripts/, 프로젝트 폴더의 *.pptx / *.pdf
#  빼는 것   : results/bigwig (1.1 GB, IGV 전용이고 재생성 쉬움 — 필요하면 --with-bigwig),
#              deeptools 중간 파일(matrix_*.gz, *.npz), 임시 파일. data/(FASTQ·BAM)는 대상 아님.
#  성질     : 바뀐 파일만 복사(두 번째부터는 몇 초). 기본은 삭제하지 않음.
# ============================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config.sh"

DEST_ROOT="${ONEDRIVE_DIR:-/Users/katiemoon/Library/CloudStorage/OneDrive-MassGeneralBrighamIncorporated/Edge lab_One drive_Results}"
DEST="$DEST_ROOT/hc_epigenetics"

DRY=0; WITH_BW=0; MIRROR=0
for a in "$@"; do
  case "$a" in
    --dry-run) DRY=1 ;;
    --with-bigwig) WITH_BW=1 ;;
    --mirror) MIRROR=1 ;;
    -h|--help) sed -n '2,18p' "$0"; exit 0 ;;
    *) echo "알 수 없는 옵션: $a  (사용법은 --help)"; exit 1 ;;
  esac
done

echo "원본  : $PROJECT_DIR"
echo "목적지: $DEST"
[[ $DRY -eq 1 ]] && echo "(모의 실행 — 실제로 복사하지 않습니다)"
echo

if [[ ! -d "$DEST_ROOT" ]]; then
  echo "!! OneDrive 폴더를 찾을 수 없습니다:"
  echo "   $DEST_ROOT"
  echo "   Finder 에서 경로를 확인한 뒤 config.sh 의 ONEDRIVE_DIR 를 고치세요."
  exit 1
fi

python3 - "$PROJECT_DIR" "$DEST" "$DRY" "$WITH_BW" "$MIRROR" <<'EOF'
import sys, os, shutil, fnmatch, datetime
src, dest, dry, with_bw, mirror = sys.argv[1], sys.argv[2], sys.argv[3]=="1", sys.argv[4]=="1", sys.argv[5]=="1"

EXCLUDE = ["matrix_*.gz", "*.npz", "tmp*.bed", "tmp*.tsv", ".DS_Store", "*.tmp", ".group_map.tsv", "._*"]
EXCLUDE_DIRS = [] if with_bw else ["bigwig"]

def skip(name, isdir=False):
    if isdir and name in EXCLUDE_DIRS: return True
    return any(fnmatch.fnmatch(name, p) for p in EXCLUDE)

def human(n):
    for u in ["B","KB","MB","GB"]:
        if n < 1024 or u == "GB": return f"{n:.0f} {u}" if u in ("B","KB") else f"{n:.1f} {u}"
        n /= 1024

planned = {}          # dest_abs -> src_abs
def plan_tree(s_dir, d_dir):
    if not os.path.isdir(s_dir): return
    for root, dirs, files in os.walk(s_dir):
        dirs[:] = [d for d in dirs if not skip(d, isdir=True) and not skip(d)]
        for f in files:
            if skip(f): continue
            sp = os.path.join(root, f)
            planned[os.path.join(d_dir, os.path.relpath(sp, s_dir))] = sp

plan_tree(os.path.join(src, "results"), os.path.join(dest, "results"))
plan_tree(os.path.join(src, "scripts"), os.path.join(dest, "scripts"))
for f in ["config.sh", "samples.tsv", "environment.yml", "README.md"]:
    p = os.path.join(src, f)
    if os.path.isfile(p): planned[os.path.join(dest, f)] = p
for f in sorted(os.listdir(src)):
    if f.lower().endswith((".pptx", ".pdf", ".docx", ".xlsx")) and os.path.isfile(os.path.join(src, f)):
        planned[os.path.join(dest, f)] = os.path.join(src, f)

def needs_copy(sp, dp):
    if not os.path.exists(dp): return True
    ss, ds = os.stat(sp), os.stat(dp)
    return ss.st_size != ds.st_size or ss.st_mtime > ds.st_mtime + 1

new = changed = same = 0; nbytes = 0
for dp, sp in sorted(planned.items()):
    if needs_copy(sp, dp):
        if os.path.exists(dp): changed += 1
        else: new += 1
        nbytes += os.path.getsize(sp)
        if not dry:
            os.makedirs(os.path.dirname(dp), exist_ok=True)
            shutil.copy2(sp, dp)
    else:
        same += 1

removed = 0
if mirror and os.path.isdir(dest):
    keep = set(planned)
    for root, dirs, files in os.walk(dest, topdown=False):
        for f in files:
            p = os.path.join(root, f)
            if f == "_SYNC_INFO.txt" or p in keep: continue
            removed += 1
            if not dry: os.remove(p)
        if not dry and not os.listdir(root) and root != dest:
            os.rmdir(root)

print(f"복사 대상 파일 : {len(planned):,} 개")
print(f"  새로 복사    : {new:,}")
print(f"  갱신         : {changed:,}")
print(f"  변화 없음    : {same:,}  (건너뜀)")
print(f"  전송량       : {human(nbytes)}")
if mirror: print(f"  OneDrive 에서 삭제 : {removed:,}")
if not with_bw: print("  bigWig 제외  : results/bigwig 는 원본 맥에만 있습니다 (--with-bigwig 로 포함 가능)")

if not dry:
    total = sum(os.path.getsize(p) for p in planned if os.path.exists(p))
    with open(os.path.join(dest, "_SYNC_INFO.txt"), "w") as fh:
        fh.write("hc_epigenetics — 결과 사본\n")
        fh.write(f"복사 시각  : {datetime.datetime.now():%Y-%m-%d %H:%M:%S}\n")
        fh.write(f"원본       : {src}\n")
        fh.write(f"파일 수    : {len(planned):,}   총 용량: {human(total)}\n")
        fh.write(f"bigWig     : {'포함' if with_bw else '제외 (원본 맥의 results/bigwig 에 있음)'}\n")
        fh.write("제외       : deeptools 중간 파일(matrix_*.gz, *.npz), 임시 파일, data/(FASTQ·BAM)\n\n")
        fh.write("-- 폴더별 용량\n")
        rd = os.path.join(dest, "results")
        if os.path.isdir(rd):
            for d in sorted(os.listdir(rd)):
                p = os.path.join(rd, d)
                if os.path.isdir(p):
                    sz = sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(p) for f in fs)
                    fh.write(f"  results/{d:<16} {human(sz)}\n")
    print(f"\n총 용량: {human(total)}   목록: {dest}/_SYNC_INFO.txt")
EOF

echo
if [[ $DRY -eq 1 ]]; then
  echo "=========== 모의 실행 끝 (실제로 복사하려면 --dry-run 없이 다시 실행) ==========="
else
  echo "=========== 완료: $DEST ==========="
  echo "OneDrive 아이콘이 초록 체크로 바뀌면 업로드가 끝난 것입니다."
  echo "참고: OneDrive '공간 절약' 모드면 파일이 클라우드에만 남을 수 있습니다."
  echo "      나중에 그대로 열려면 해당 폴더 우클릭 → '항상 이 장치에 유지'."
fi
