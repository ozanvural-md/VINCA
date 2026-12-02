#!/usr/bin/env bash
# Installs a git pre-commit hook that runs tools/phi_check.py on the files being committed.
# A commit is refused when the check finds anything. Run once after cloning:  bash tools/install_hooks.sh
# The hook reads config/config.sh (if present) for the optional local inputs VINCAS_PHI_PATTERNS and
# VINCAS_NAME_LIST (never committed).
set -euo pipefail
ROOT="$(git rev-parse --show-toplevel)"
HOOK="$ROOT/.git/hooks/pre-commit"
cat > "$HOOK" <<'HOOK'
#!/usr/bin/env bash
# VINCA privacy check (installed by tools/install_hooks.sh)
cd "$(git rev-parse --show-toplevel)"
files=$(git diff --cached --name-only --diff-filter=ACMR)
[ -z "$files" ] && exit 0
# read only the two optional local inputs from config/config.sh (the rest of that file is not loaded)
[ -f config/config.sh ] && eval "$(grep -E '^export VINCAS_(PHI_PATTERNS|NAME_LIST)=' config/config.sh)"
PY=$(command -v python3 || command -v python)
# shellcheck disable=SC2086
if ! "$PY" tools/phi_check.py $files; then
  echo "pre-commit: privacy check failed - commit refused. Fix the findings (or mark a reviewed line with 'phi-ok')."
  exit 1
fi
HOOK
chmod +x "$HOOK"
echo "installed: $HOOK"
