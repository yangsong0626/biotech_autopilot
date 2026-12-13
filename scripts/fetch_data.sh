#!/usr/bin/env bash
set -e
# data/ is not in the repo (its contents are gitignored), so create it on a fresh clone
mkdir -p "$(dirname "$0")/../data"
cd "$(dirname "$0")/../data"
[ -d moonshot ] || git clone --depth 1 https://github.com/postera-ai/COVID_moonshot_submissions moonshot
