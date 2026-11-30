#!/bin/bash
# Installs mermaid-cli (pinned in envs/docs/package.json and package-lock.json) and the headless
# browser puppeteer drives into .envs/docs/ (milestone M14b; envs/docs.yml), with npm's cache and
# puppeteer's browser cache there too: nothing goes to the home directory.
#   validation/docs/setup_mermaid.sh            # from the repository's top directory
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
env=$root/.envs/docs
[ -x "$env/bin/node" ] || { echo "no $env: conda env create -p .envs/docs -f envs/docs.yml first" >&2; exit 1; }
export PATH=$env/bin:$PATH
export npm_config_cache=$env/cache/npm npm_config_userconfig=$env/npmrc npm_config_update_notifier=false
export PUPPETEER_CACHE_DIR=$env/cache/puppeteer XDG_CACHE_HOME=$env/cache XDG_CONFIG_HOME=$env/config
mkdir -p "$env/node" "$env/cache" "$env/config"
touch "$env/npmrc"
cp "$root/envs/docs/package.json" "$env/node/"
if [ -f "$root/envs/docs/package-lock.json" ]; then
    cp "$root/envs/docs/package-lock.json" "$env/node/"
    (cd "$env/node" && npm ci --no-audit --no-fund)
else
    (cd "$env/node" && npm install --no-audit --no-fund)
    cp "$env/node/package-lock.json" "$root/envs/docs/package-lock.json"
fi
"$env/node/node_modules/.bin/mmdc" --version
