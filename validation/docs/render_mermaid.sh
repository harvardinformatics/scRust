#!/bin/bash
# Renders every ```mermaid block of the user guide (docs/guide/*.md; milestone M14b) to SVG with
# mermaid-cli in the hermetic env .envs/docs (envs/docs.yml, validation/docs/setup_mermaid.sh): the
# check that GitHub's Mermaid renderer has syntax it can draw. A block that does not parse fails
# the render, and the script with it.
#   validation/docs/render_mermaid.sh <out dir>       # from the repository's top directory
# Output: <out dir>/<page>_<n>.mmd and .svg, and render.tsv (page, block, line, status, svg bytes).
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
env=$root/.envs/docs
mmdc=$env/node/node_modules/.bin/mmdc
[ -x "$mmdc" ] || { echo "no $mmdc: run validation/docs/setup_mermaid.sh" >&2; exit 1; }
[ $# -eq 1 ] || { echo "usage: render_mermaid.sh <out dir>" >&2; exit 2; }
out=$1
mkdir -p "$out"
export PATH=$env/bin:$PATH PUPPETEER_CACHE_DIR=$env/cache/puppeteer XDG_CACHE_HOME=$env/cache XDG_CONFIG_HOME=$env/config
printf '{"args": ["--no-sandbox"]}\n' > "$out/puppeteer.json"
printf 'page\tblock\tline\tstatus\tsvg_bytes\n' > "$out/render.tsv"
status=0
for md in "$root"/docs/guide/*.md; do
    page=$(basename "$md" .md)
    # each block: its first line number, then its lines, into <page>_<n>.mmd
    awk -v out="$out" -v page="$page" '
        /^```mermaid[[:space:]]*$/ { n++; f = out "/" page "_" n ".mmd"; printf "" > f; print n "\t" NR + 1; inb = 1; next }
        inb && /^```[[:space:]]*$/ { inb = 0; close(f); next }
        inb { print > f }' "$md" > "$out/$page.blocks"
    while IFS=$'\t' read -r n line; do
        mmd=$out/${page}_$n.mmd svg=$out/${page}_$n.svg
        if "$mmdc" -q -p "$out/puppeteer.json" -i "$mmd" -o "$svg" > "$out/${page}_$n.log" 2>&1 && [ -s "$svg" ] && ! grep -q 'Syntax error' "$svg"; then
            printf '%s\t%s\t%s\trendered\t%s\n' "$page.md" "$n" "$line" "$(stat -c %s "$svg")" >> "$out/render.tsv"
        else
            printf '%s\t%s\t%s\tFAILED\t-\n' "$page.md" "$n" "$line" >> "$out/render.tsv"
            cat "$out/${page}_$n.log" >&2
            status=1
        fi
    done < "$out/$page.blocks"
    rm -f "$out/$page.blocks"
done
column -t -s $'\t' "$out/render.tsv"
exit $status
