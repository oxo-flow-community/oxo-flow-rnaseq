#!/usr/bin/env bash
# Executed + plan tests for the STAR index builder (prepare_genome::star_index).
# Verifies it consumes config.fasta/config.gtf through the processed reference
# chain (not hardcoded fixture paths), handles missing/stale outputs and
# failure injection, and stages a user-supplied config.star_index directory.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

fail() { echo "FAIL: $*" >&2; exit 1; }

extract_rule_shell() {
    local wf="$1" rule="$2" out="$3"
    "$OXO" debug "$wf" --rule "$rule" > "$TMP/debug.txt" 2>&1
    awk -v rule="$rule" '
        $0 == "── Rule: " rule " ──" { in_rule = 1; next }
        in_rule && /^── Rule: / { exit }
        in_rule && /^  Shell \(expanded\): / {
            in_shell = 1
            line = $0
            sub(/^  Shell \(expanded\): /, "", line)
            print line
            next
        }
        in_shell && /^  Dependencies:/ { exit }
        in_shell { print }
    ' "$TMP/debug.txt" > "$out"
    test -s "$out" || fail "could not extract shell for rule $rule from $wf"
}

# Stub STAR: logs argv, writes SAindex unless STUB_STAR_MODE=fail|empty.
mkdir -p "$TMP/bin"
cat > "$TMP/bin/STAR" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_STAR_LOG:?}"
mode=${STUB_STAR_MODE:-ok}
[ "$mode" = "fail" ] && exit 1
if [ "$mode" = "empty" ]; then exit 0; fi
dir=""
prev=""
nbases=""
for a in "$@"; do
    if [ "$prev" = "--genomeDir" ]; then dir="$a"; fi
    if [ "$prev" = "--genomeSAindexNbases" ]; then nbases="$a"; fi
    prev="$a"
done
if [ "$mode" = "strict-small" ]; then
    [ -n "$nbases" ] || { echo "stub STAR: --genomeSAindexNbases missing (STAR default 14 too large)" >&2; exit 1; }
    [ "$nbases" -le "${STUB_STAR_MAX_NBASES:?}" ] || { echo "stub STAR: --genomeSAindexNbases $nbases exceeds $STUB_STAR_MAX_NBASES for this genome" >&2; exit 1; }
fi
[ -n "$dir" ] || { echo "stub STAR: no --genomeDir" >&2; exit 1; }
mkdir -p "$dir"
printf 'sa' > "$dir/SA"
printf 'saindex' > "$dir/SAindex"
printf 'params\n' > "$dir/genomeParameters.txt"
STUB
chmod +x "$TMP/bin/STAR"
# Stub samtools faidx: writes <path>.fai with the requested genome length
# (STUB_FASTA_LEN override or actual FASTA base count). Deliberately only
# supports faidx, matching the upstream STAR index preparation call.
cat > "$TMP/bin/samtools" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_SAMTOOLS_LOG:?}"
[ "${1:-}" = "faidx" ] || { echo "stub samtools: unsupported command: $*" >&2; exit 1; }
target=""
for a in "$@"; do target="$a"; done
[ -s "$target" ] || { echo "stub samtools: missing fasta $target" >&2; exit 1; }
len=${STUB_FASTA_LEN:-}
if [ -z "$len" ]; then
    len=$(python3 - "$target" <<'PY'
import sys
n = 0
with open(sys.argv[1]) as fh:
    for line in fh:
        if not line.startswith(">"):
            n += len(line.strip())
print(n)
PY
)
fi
printf 'chr1\t%s\t0\t60\t61\n' "$len" > "${target}.fai"
STUB
chmod +x "$TMP/bin/samtools"
# Stub gawk: logs the upstream program text and evaluates the same
# min(14, int((log2(sum))/2 - 1)) formula on the .fai argument.
cat > "$TMP/bin/gawk" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_GAWK_LOG:?}"
fai=""
for a in "$@"; do fai="$a"; done
[ -s "$fai" ] || { echo "stub gawk: missing fai $fai" >&2; exit 1; }
awk '{sum += $2} END { if (sum <= 0) exit 1; v = (log(sum)/log(2))/2 - 1; if (v > 14) printf "%.0f\n", 14; else printf "%d\n", int(v) }' "$fai"
STUB
chmod +x "$TMP/bin/gawk"
export PATH="$TMP/bin:$PATH"
export STUB_SAMTOOLS_LOG="$TMP/samtools.log" STUB_GAWK_LOG="$TMP/gawk.log"

# 1. Default config builder is config-driven, not fixture-hardcoded.
extract_rule_shell "$ROOT/main.oxoflow" "prepare_genome::star_index" "$TMP/default.shell"
grep -F -q 'results/reference/genome.fa' "$TMP/default.shell" || fail "builder does not consume processed genome"
grep -F -q 'results/reference/gtf.processed.gtf' "$TMP/default.shell" || fail "builder does not consume processed GTF"
if grep -F -q 'test/fixtures/reference' "$TMP/default.shell"; then
    fail "builder hardcodes fixture paths"
fi

setup_work() {
    local w="$1"
    rm -rf "$w"
    mkdir -p "$w/results/reference"
    printf '>chr1\nACGT\n' > "$w/results/reference/genome.fa"
    printf 'chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' \
        > "$w/results/reference/gtf.processed.gtf"
}

# Static rule-resource check: upstream nf-core/rnaseq 3.28.0
# modules/nf-core/star/genomegenerate/main.nf uses process_high (conf/base.config:
# 12 cpus / 72 GB). Keep this pinned to the upstream process label.
python3 - "$ROOT/modules/prepare_genome.oxoflow" <<'PY'
import re, sys
text = open(sys.argv[1]).read()
m = re.search(r'name = "star_index".*?\[rules\.resources\]\s*\nthreads = (\d+)\s*\nmemory = "([^"]+)"', text, re.S)
assert m, "could not find star_index resources"
assert m.group(1) == "12", f"star_index threads={m.group(1)}, expected upstream process_high 12"
assert m.group(2) == "72G", f"star_index memory={m.group(2)}, expected upstream process_high 72G"
PY

# 2. Default build succeeds, gets the processed reference paths, and clears stale output.
W="$TMP/default_work"
setup_work "$W"
mkdir -p "$W/results/reference/star_index"
printf 'stale\n' > "$W/results/reference/star_index/OLD_STALE"
export STUB_STAR_LOG="$TMP/star.log"
: > "$STUB_STAR_LOG"
( cd "$W" && bash "$TMP/default.shell" ) > "$W/run.log" 2>&1 || { cat "$W/run.log" >&2; fail "default STAR build shell failed"; }
test -s "$W/results/reference/star_index/SAindex" || fail "default build did not publish SAindex"
test ! -e "$W/results/reference/star_index/OLD_STALE" || fail "stale index file survived rebuild"
grep -F -q -- '--genomeFastaFiles results/reference/genome.fa' "$STUB_STAR_LOG" || fail "STAR did not receive processed genome path"
grep -F -q -- '--sjdbGTFfile results/reference/gtf.processed.gtf' "$STUB_STAR_LOG" || fail "STAR did not receive processed GTF path"
threads=$(grep -oE -- '--runThreadN [0-9]+' "$STUB_STAR_LOG" | awk '{print $2}' | head -1 || true)
[ -n "$threads" ] && [ "$threads" -ge 1 ] && [ "$threads" -le 12 ] \
    || fail "STAR did not receive a valid thread count (declared 12, clamped to host): '$threads'"
# Pre-fix behaviour: STAR itself defaults to --genomeSAindexNbases 14, which is
# too large for small genomes (STAR fails with "EXITING because of FATAL ERROR:
# Genome a few million bases is too small for the default --genomeSAindexNbases
# 14"). Verify the builder computes the upstream gawk formula instead.
grep -F -q 'log(sum)/log(2))/2 - 1 > 14' "$STUB_GAWK_LOG" \
    || fail "builder did not invoke gawk with the upstream NUM_BASES formula"
grep -E -q '^faidx .*/star_index\.[^/]+/genome\.fa$' "$STUB_SAMTOOLS_LOG" \
    || fail "builder did not run samtools faidx on a scratch-staged copy of the processed genome"
[ ! -e "$W/results/reference/genome.fa.fai" ] || fail "samtools faidx wrote a .fai beside the shared reference output"
nbases=$(grep -oE -- '--genomeSAindexNbases [0-9]+' "$STUB_STAR_LOG" | awk '{print $2}' | head -1 || true)
# fixture genome here is 4 bp -> log2(4)/2 - 1 = 0
[ "$nbases" = "0" ] || fail "expected computed --genomeSAindexNbases 0 for 4 bp genome, got '$nbases'"
limit_ram=$(grep -oE -- '--limitGenomeGenerateRAM [0-9]+' "$STUB_STAR_LOG" | awk '{print $2}' | head -1 || true)
mem_mb=$(grep -oE '\$\(\( [0-9]+ \* 1048576 \* 9 / 10 \)\)' "$TMP/default.shell" | grep -oE '[0-9]+' | head -1 || true)
[ -n "$mem_mb" ] || fail "builder shell has no memory-derived limitGenomeGenerateRAM expression"
expected_ram=$(( mem_mb * 1048576 * 9 / 10 ))
[ "$limit_ram" = "$expected_ram" ] \
    || fail "STAR --limitGenomeGenerateRAM '$limit_ram' != 90% of effective task memory bytes ($expected_ram)"
echo "  STAR builder uses processed config-driven reference, upstream SAindexNbases/RAM derivation, and clears stale output PASS"

# 2b. SAindexNbases derivation on realistic small and large genomes:
#     small (1,000,000 bp) -> int(log2(1e6)/2 - 1) = 8 (< default 14), while
#     a STAR that requires <=13 bases rejects the default 14 but accepts 8;
#     large (2^31 bp) -> capped at 14. RAM is always 90% of task memory bytes.
W="$TMP/small_genome_work"
setup_work "$W"
: > "$STUB_STAR_LOG"; : > "$STUB_GAWK_LOG"; : > "$STUB_SAMTOOLS_LOG"
( cd "$W" && STUB_FASTA_LEN=1000000 STUB_STAR_MODE=strict-small STUB_STAR_MAX_NBASES=13 \
    bash "$TMP/default.shell" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "small-genome STAR build failed (default 14 would be rejected)"; }
nbases=$(grep -oE -- '--genomeSAindexNbases [0-9]+' "$STUB_STAR_LOG" | awk '{print $2}' | head -1 || true)
[ "$nbases" = "8" ] || fail "1,000,000 bp genome should yield --genomeSAindexNbases 8, got '$nbases'"
# Prove the same strict stub rejects the pre-fix implicit default 14.
set +e
STUB_STAR_LOG="$TMP/star14.log" PATH="$TMP/bin:$PATH" STUB_STAR_MODE=strict-small STUB_STAR_MAX_NBASES=13 \
    STAR --genomeDir "$W/dummy" --genomeSAindexNbases 14 > "$W/star14.log" 2>&1
rc14=$?
set -e
[ "$rc14" -ne 0 ] || fail "strict-small STAR stub unexpectedly accepted default --genomeSAindexNbases 14"
grep -F -q 'exceeds 13' "$W/star14.log" || fail "strict-small STAR rejection message missing"
[ ! -e "$W/results/reference/genome.fa.fai" ] || fail "samtools faidx wrote a .fai beside the shared reference output"
W="$TMP/big_genome_work"
setup_work "$W"
: > "$STUB_STAR_LOG"; : > "$STUB_GAWK_LOG"; : > "$STUB_SAMTOOLS_LOG"
( cd "$W" && STUB_FASTA_LEN=2147483648 bash "$TMP/default.shell" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "large-genome STAR build failed"; }
nbases=$(grep -oE -- '--genomeSAindexNbases [0-9]+' "$STUB_STAR_LOG" | awk '{print $2}' | head -1 || true)
[ "$nbases" = "14" ] || fail "2^31 bp genome should cap --genomeSAindexNbases at 14, got '$nbases'"
echo "  STAR builder SAindexNbases derivation (small <14, cap 14, default-14 failure mode) PASS"

# 3. Failure injection: nonzero STAR and silent-no-output STAR both fail closed.
for mode in fail empty; do
    W="$TMP/${mode}_work"
    setup_work "$W"
    : > "$STUB_STAR_LOG"
    set +e
    ( cd "$W" && STUB_STAR_MODE="$mode" bash "$TMP/default.shell" ) > "$W/run.log" 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || fail "STAR mode=$mode unexpectedly succeeded"
    [ ! -e "$W/results/reference/star_index/SAindex" ] || fail "STAR mode=$mode left a stale/bogus SAindex"
    [ ! -e "$W/results/reference/star_index" ] || fail "STAR mode=$mode left a partial output dir"
done
echo "  STAR builder failure injection fails closed PASS"

# 4. User-supplied index directory is staged; missing SAindex and stale output fail closed.
V="$TMP/variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"
cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"
mkdir -p "$V/test"; cp -R "$ROOT/test/fixtures" "$V/test/fixtures"
sed 's|^star_index = ""$|star_index = "useridx"|' "$ROOT/main.oxoflow" > "$V/main.oxoflow"
grep -q '^star_index = "useridx"$' "$V/main.oxoflow" || fail "variant override failed"
extract_rule_shell "$V/main.oxoflow" "prepare_genome::star_index" "$TMP/user.shell"
grep -F -q 'useridx' "$TMP/user.shell" || fail "user star_index path not rendered"
W="$TMP/user_work"
setup_work "$W"
mkdir -p "$W/useridx"
printf 'sa' > "$W/useridx/SA"
printf 'user-saindex' > "$W/useridx/SAindex"
( cd "$W" && bash "$TMP/user.shell" ) > "$W/run.log" 2>&1 || { cat "$W/run.log" >&2; fail "user-supplied index staging failed"; }
[ -L "$W/results/reference/star_index" ] || fail "user-supplied index is not staged as a symlink"
[ -s "$W/results/reference/star_index/SAindex" ] || fail "staged user index missing SAindex"
# Stale auto-built output dir + missing user SAindex: must fail closed and replace stale dir.
rm -f "$W/useridx/SAindex"
rm -rf "$W/results/reference/star_index"
mkdir -p "$W/results/reference/star_index"
printf 'stale-auto\n' > "$W/results/reference/star_index/SAindex"
set +e
( cd "$W" && bash "$TMP/user.shell" ) > "$W/run.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "missing user SAindex unexpectedly succeeded"
grep -F -q 'lacks an SAindex' "$W/run.log" || fail "missing user SAindex error not explicit"
[ ! -e "$W/results/reference/star_index/SAindex" ] || fail "stale auto index survived failed user staging"
echo "  STAR user-supplied index staging + missing/stale fail-closed PASS"

# 5. Alternate config paths propagate through the reference chain; dry-run shows
#    the configured reference inputs instead of fixtures (and no reference build).
V2="$TMP/alt"
mkdir -p "$V2/refs"
cp -R "$ROOT/modules" "$V2/modules"
cp -R "$ROOT/scripts" "$V2/scripts"
cp -R "$ROOT/envs" "$V2/envs"
cp -R "$ROOT/assets" "$V2/assets"
mkdir -p "$V2/test"; cp -R "$ROOT/test/fixtures" "$V2/test/fixtures"
printf '>altchr\nACGTACGT\n' > "$V2/refs/alt.fa"
printf 'altchr\tsrc\texon\t1\t8\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' > "$V2/refs/alt.gtf"
sed -e 's|^fasta = "test/fixtures/reference/genome.fa"$|fasta = "refs/alt.fa"|' \
    -e 's|^gtf = "test/fixtures/reference/genes.gtf"$|gtf = "refs/alt.gtf"|' \
    "$ROOT/main.oxoflow" > "$V2/main.oxoflow"
grep -q '^fasta = "refs/alt.fa"$' "$V2/main.oxoflow" || fail "alt fasta override failed"
grep -q '^gtf = "refs/alt.gtf"$' "$V2/main.oxoflow" || fail "alt gtf override failed"
( cd "$V2" && "$OXO" dry-run --json main.oxoflow --samples first:1 > dry.json 2>dry.err ) || { cat "$V2/dry.err" >&2; fail "alt-config dry-run failed"; }
python3 - "$V2/dry.json" <<'PY'
import json, sys
j = json.load(open(sys.argv[1]))
assert not j.get("reference_builds"), f"unexpected pre-DAG reference builds: {j.get('reference_builds')}"
cmds = {p["name"]: p["command"] for p in j["plan"]}
fa = cmds.get("prepare_genome::fa_gunzip", "")
gtf = cmds.get("prepare_genome::gtf_gunzip", "")
assert "refs/alt.fa" in fa, f"fa_gunzip not driven by config.fasta: {fa}"
assert "refs/alt.gtf" in gtf, f"gtf_gunzip not driven by config.gtf: {gtf}"
assert "test/fixtures/reference" not in fa and "test/fixtures/reference" not in gtf
star = cmds.get("prepare_genome::star_index", "")
assert "results/reference/genome.fa" in star and "results/reference/gtf.processed.gtf" in star
assert "test/fixtures/reference" not in star
key = [p for p in j["plan"] if p["name"] == "prepare_genome::star_index"]
assert key and key[0]["status"] == "run"
order = {p["name"]: i for i, p in enumerate(j["plan"])}
assert order["prepare_genome::star_index"] < order["alignment::star_align_samples_S1"], \
    "STAR index builder does not precede STAR alignment"
PY
# URL-like config values propagate verbatim into the configured reference
# inputs. The engine does not download them; oxo-flow >= 0.38 fails a dry-run
# closed when a required source input does not exist, and the reported
# missing-source blockers must name the exact configured URLs (proving the
# builder is wired to the config, not to fixture constants). The plain
# local-path override above already covers the runnable plan/command case.
set +e
( cd "$V2" && "$OXO" dry-run --json main.oxoflow --samples first:1 \
    fasta=https://example.invalid/alt.fa gtf=https://example.invalid/alt.gtf > url.json 2>url.err )
url_rc=$?
set -e
[ "$url_rc" -ne 0 ] || fail "nonexistent URL-like reference inputs unexpectedly passed dry-run"
grep -F -q 'https://example.invalid/alt.fa' "$V2/url.err" \
    || { cat "$V2/url.err" >&2; fail "URL-like fasta config did not propagate to missing-source blocker"; }
grep -F -q 'https://example.invalid/alt.gtf' "$V2/url.err" \
    || { cat "$V2/url.err" >&2; fail "URL-like gtf config did not propagate to missing-source blocker"; }
grep -F -q 'fa_gunzip' "$V2/url.err" || fail "missing-source blocker does not name fa_gunzip"
grep -F -q 'gtf_gunzip' "$V2/url.err" || fail "missing-source blocker does not name gtf_gunzip"
echo "  STAR builder alternate config paths/URL-like values + no fixture leak PASS"
echo "  star_index_test PASS"
