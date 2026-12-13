#!/bin/bash
# Synchronise the proposals document (concept note and call adaptations, from ACTIUM² to services) with its
# Overleaf project (6b1f0c72f52a8b25573e0d0d), cloned in reports/proposals_2027 (git remote "overleaf", ignored by
# this repository): local changes are committed, the Overleaf changes pulled (rebase), then everything pushed.
# Usage: bash scripts/proposals_2027/sync.sh [message]
# First clone: git clone -o overleaf https://git@git.overleaf.com/6b1f0c72f52a8b25573e0d0d reports/proposals_2027
set -e
cd "$(dirname "$0")/../../reports/proposals_2027"
git add -A
git diff --cached --quiet || git commit -q -m "${1:-Local edits $(date +%F)}"
git pull -q --rebase overleaf main
git push -q overleaf main
echo "PROPOSALS: $(git log -1 --format='%h %s' | cut -c1-70) [$(git status -sb | head -1 | sed 's/## //')]"
