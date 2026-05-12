#!/usr/bin/env bash
set -euo pipefail

usage() {
  printf 'Usage: %s [--dry-run] CONFIG.json\n' "$0" >&2
}

dry_run=0
if [[ "${1:-}" == "--dry-run" ]]; then
  dry_run=1
  shift
fi

if [[ "$#" -ne 1 ]]; then
  usage
  exit 2
fi

config_path="$1"
if [[ ! -f "$config_path" ]]; then
  printf 'error: config file not found: %s\n' "$config_path" >&2
  exit 2
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "$script_dir/.." && pwd)"

args=()
if [[ "$dry_run" -eq 1 ]]; then
  args+=(--dry-run)
fi
args+=("$config_path")

exec python3 "$repo_root/codex_local/lib/workflow.py" "${args[@]}"
