#!/bin/bash
# The committed fixtures stored gzipped (milestone M40; validation/manifest.toml, the entries with
# sha256_uncompressed). Their recipes write them uncompressed, under the names without .gz; after
# regenerating some, run this from the repository's top directory:
#   bash validation/fixtures_gzip.sh
# For every such entry whose uncompressed file exists, it checks the file against sha256_uncompressed,
# then replaces it with <file>.gz (gzip -9n: no name, no time stamp). A differing file is left as it is
# and reported (exit status 1): the regenerated fixture is not the recorded one.
set -uo pipefail
cd "$(dirname "$0")/.."
status=0
n=0
while IFS=$'\t' read -r gzpath want; do
    f=${gzpath%.gz}
    [ -e "$f" ] || continue
    got=$(sha256sum "$f" | cut -d' ' -f1)
    if [ "$got" != "$want" ]; then
        echo "$f: sha256 $got, recorded $want; left uncompressed" >&2
        status=1
        continue
    fi
    gzip -9n -c "$f" > "$gzpath" && rm "$f"
    n=$((n + 1))
done < <(awk '/^path = /{gsub(/"/, "", $3); p = $3} /^sha256_uncompressed = /{gsub(/"/, "", $3); print p "\t" $3}' validation/manifest.toml)
echo "$n fixture(s) gzipped"
exit $status
