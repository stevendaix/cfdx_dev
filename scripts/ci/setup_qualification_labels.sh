#!/usr/bin/env bash
# Optional one-time bootstrap for qualification:* labels. Never deletes or
# overwrites existing labels. Requires an authenticated GitHub CLI.
# The whole label list is validated before anything is created, and rerunning
# is safe: labels that already exist are kept as they are.
set -euo pipefail

if (($# != 0)); then
  echo "Usage: bash scripts/ci/setup_qualification_labels.sh" >&2
  exit 2
fi
if ! command -v gh >/dev/null 2>&1; then
  echo "GitHub CLI (gh) is required: https://cli.github.com/" >&2
  exit 2
fi
if ! command -v python3 >/dev/null 2>&1; then
  echo "Python 3 (python3) is required" >&2
  exit 2
fi

script_path="${BASH_SOURCE[0]}"
if command -v readlink >/dev/null 2>&1; then
  resolved="$(readlink -f -- "$script_path" 2>/dev/null || true)"
  if [[ -n "$resolved" ]]; then
    script_path="$resolved"
  fi
fi
ROOT="$(cd -- "$(dirname -- "$script_path")/../.." && pwd -P)"
# gh resolves the target repository from the working directory (or GH_REPO);
# pin both to this checkout so labels can never land in another repository.
cd "$ROOT"
unset GH_REPO

tmpdir="$(mktemp -d "${TMPDIR:-/tmp}/cfdx-qualification-labels.XXXXXX")"
trap 'rm -rf -- "$tmpdir"' EXIT
labels_file="$tmpdir/labels.tsv"
existing_file="$tmpdir/existing.txt"

# Capture the producer output instead of using process substitution, whose
# failure set -e would silently swallow (creating nothing, or only part of
# the list, while still exiting 0).
python3 "$ROOT/scripts/ci/qualification.py" labels --tsv >"$labels_file"

gh auth status >/dev/null
gh label list --limit 1000 --json name --jq '.[].name' >"$existing_file"

# Validate everything before the first mutation. GitHub label limits: name
# at most 50 characters, description at most 100 characters.
python3 - "$labels_file" "$existing_file" <<'PY'
import re
import sys
from pathlib import Path


def fail(message):
    print(f"setup_qualification_labels: {message}", file=sys.stderr)
    raise SystemExit(2)


def read_lines(path, what):
    data = Path(path).read_bytes()
    if len(data) > 262144:
        fail(f"{what} output is implausibly large")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        fail(f"{what} output is not valid UTF-8")
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def has_control(value):
    return any(ord(char) < 32 or 127 <= ord(char) < 160 for char in value)


rows = read_lines(sys.argv[1], "qualification.py labels")
if not rows:
    fail("no qualification labels configured")
if len(rows) > 1024:
    fail("implausibly many qualification labels configured")
seen = set()
for row in rows:
    if row.count("\t") != 1:
        fail(f"malformed label row: {row!r}")
    label, description = row.split("\t")
    if not re.fullmatch(r"qualification:[a-z][a-z0-9-]*", label):
        fail(f"invalid qualification label: {label!r}")
    if len(label) > 50:
        fail(f"label name exceeds GitHub's 50-character limit: {label}")
    if label in seen:
        fail(f"duplicate qualification label: {label}")
    seen.add(label)
    if (
        not 1 <= len(description) <= 100
        or description != description.strip()
        or has_control(description)
    ):
        fail(
            f"invalid description for {label}: GitHub descriptions are "
            "1-100 characters without surrounding whitespace or controls"
        )

existing = read_lines(sys.argv[2], "gh label list")
if len(existing) >= 1000:
    fail(
        "gh label list reached --limit 1000; cannot prove which "
        "qualification labels already exist"
    )
for name in existing:
    if not name or has_control(name):
        fail(f"malformed existing label name from gh: {name!r}")
PY

while IFS=$'\t' read -r label description || [[ -n "$label" ]]; do
  # GitHub label names are unique case-insensitively.
  if grep -Fqix -- "$label" "$existing_file"; then
    echo "Already exists: $label"
  else
    if ! gh label create "$label" --color=1D76DB \
      --description="$description"; then
      echo "Failed to create label: $label" \
        "(existing labels are kept; rerun to retry)" >&2
      exit 1
    fi
    echo "Created: $label"
  fi
done <"$labels_file"
