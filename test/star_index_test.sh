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
for a in "$@"; do
    if [ "$prev" = "--genomeDir" ]; then dir="$a"; fi
    prev="$a"
done
[ -n "$dir" ] || { echo "stub STAR: no --genomeDir" >&2; exit 1; }
mkdir -p "$dir"
printf 'sa' > "$dir/SA"
printf 'saindex' > "$dir/SAindex"
printf 'params\n' > "$dir/genomeParameters.txt"
STUB
chmod +x "$TMP/bin/STAR"
export PATH="$TMP/bin:$PATH"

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
[ -n "$threads" ] && [ "$threads" -ge 1 ] && [ "$threads" -le 8 ] \
    || fail "STAR did not receive a valid thread count (declared 8, clamped to host): '$threads'"
echo "  STAR builder uses processed config-driven reference and clears stale output PASS"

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
