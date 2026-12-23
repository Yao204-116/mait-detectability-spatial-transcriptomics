#!/usr/bin/env bash
# One-shot GitHub push + tag + Zenodo DOI + Data/Code Availability fill.
# Tokens are read from environment only and never written to disk.
#
#   export GITHUB_TOKEN="ghp_..."          # required
#   export ZENODO_TOKEN="..."              # optional; if absent, use Zenodo GitHub web integration
#   bash scripts/shell/publish_github_zenodo.sh [--dry-run]
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
PY="${MAIT_PY:-$(command -v python || command -v python3)}"
"$PY" "$REPO_ROOT/scripts/python/publish_repo.py" "$@"
