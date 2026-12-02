#!/usr/bin/env bash
set -e
cd "$(dirname "$0")/../data"
[ -d moonshot ] || git clone --depth 1 https://github.com/postera-ai/COVID_moonshot_submissions moonshot
