#!/usr/bin/env bash
# Offline regression test for the MultiQC publish step (multiqc and
# multiqc_pseudo): stale html/data/plots and nested debris from prior runs
# must be replaced idempotently under --rerun.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

cd "$ROOT"
"$OXO" debug main.oxoflow > "$TMP/debug.txt" 2>&1

extract_publish() {
    local rule="$1" out="$2"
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
    ' "$TMP/debug.txt" > "$TMP/$rule.shell"
    awk '/^mkdir -p results\/multiqc\//{p=1} p{print} p && /^rm -rf mqc_stage$/{exit}' \
        "$TMP/$rule.shell" > "$out"
    test -s "$out"
    grep -F -q 'rm -rf results/multiqc/star_salmon/multiqc_report.html' "$out"
    grep -F -q 'rm -rf results/multiqc/star_salmon/multiqc_report_data' "$out"
    grep -F -q 'rm -rf results/multiqc/star_salmon/multiqc_report_plots' "$out"
}

test_publish_rule() {
    local rule="$1"
    local dir="$TMP/run_$rule"
    mkdir -p "$dir"
    extract_publish "$rule" "$dir/publish.sh"
    (
        cd "$dir"
        # Pre-existing published outputs with nested debris from an earlier
        # failed publish/rerun.
        mkdir -p results/multiqc/star_salmon/multiqc_report_data/multiqc_report_data
        mkdir -p results/multiqc/star_salmon/multiqc_report_plots/multiqc_report_plots
        printf 'stale-nested\n' > results/multiqc/star_salmon/multiqc_report_data/multiqc_report_data/old.txt
        printf 'stale-nested\n' > results/multiqc/star_salmon/multiqc_report_plots/multiqc_report_plots/old.txt
        printf 'old-html\n' > results/multiqc/star_salmon/multiqc_report.html

        mkdir -p mqc_stage/multiqc_report_data mqc_stage/multiqc_report_plots
        printf 'new-html-1\n' > mqc_stage/multiqc_report.html
        printf 'data-1\n' > mqc_stage/multiqc_report_data/data.txt
        printf 'plot-1\n' > mqc_stage/multiqc_report_plots/plot.txt
        bash publish.sh

        grep -F -x -q 'new-html-1' results/multiqc/star_salmon/multiqc_report.html
        test -f results/multiqc/star_salmon/multiqc_report_data/data.txt
        test ! -e results/multiqc/star_salmon/multiqc_report_data/multiqc_report_data
        test ! -e results/multiqc/star_salmon/multiqc_report_plots/multiqc_report_plots
        test ! -e results/multiqc/star_salmon/multiqc_report_data/old.txt
        test ! -e mqc_stage

        # Second publish (rerun) over already-replaced outputs.
        mkdir -p mqc_stage/multiqc_report_data mqc_stage/multiqc_report_plots
        printf 'new-html-2\n' > mqc_stage/multiqc_report.html
        printf 'data-2\n' > mqc_stage/multiqc_report_data/data.txt
        printf 'plot-2\n' > mqc_stage/multiqc_report_plots/plot.txt
        bash publish.sh

        grep -F -x -q 'new-html-2' results/multiqc/star_salmon/multiqc_report.html
        grep -F -x -q 'data-2' results/multiqc/star_salmon/multiqc_report_data/data.txt
        grep -F -x -q 'plot-2' results/multiqc/star_salmon/multiqc_report_plots/plot.txt
        test ! -e results/multiqc/star_salmon/multiqc_report_data/multiqc_report_data
        test ! -e results/multiqc/star_salmon/multiqc_report_plots/multiqc_report_plots
        test ! -e mqc_stage
    )
}

echo "==> MultiQC publish idempotency (multiqc)"
test_publish_rule multiqc
echo "  multiqc publish replaces stale html/data/plots and clears nested debris"

echo "==> MultiQC publish idempotency (multiqc_pseudo)"
test_publish_rule multiqc_pseudo
echo "  multiqc_pseudo publish replaces stale html/data/plots and clears nested debris"

echo "  multiqc publish tests PASS"
