#!/bin/bash
# Synchronise the roadmap 2027 with its Overleaf project (6b187f65472be9f16246cb89), cloned in
# reports/roadmap_2026-12 (git remote "overleaf", ignored by this repository): local changes are committed,
# the Overleaf changes pulled (rebase), then everything pushed.
# Usage: bash scripts/roadmap_2026-12/sync.sh [message]      (figures: python scripts/roadmap_2026-12/make_figures.py)
# First clone: git clone -o overleaf https://git@git.overleaf.com/6b187f65472be9f16246cb89 reports/roadmap_2026-12
set -e
cd "$(dirname "$0")/../../reports/roadmap_2026-12"
git add -A
git diff --cached --quiet || git commit -q -m "${1:-Local edits $(date +%F)}"
git pull -q --rebase overleaf main
git push -q overleaf main
echo "ROADMAP: $(git log -1 --format='%h %s' | cut -c1-70) [$(git status -sb | head -1 | sed 's/## //')]"
