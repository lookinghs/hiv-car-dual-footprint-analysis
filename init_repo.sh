#!/bin/sh
# Repository initialization helper for the HIV CAR dual-footprint analysis.
#
# Usage (run from this directory):
#   ./init_repo.sh "<your name>" "<your email>" [remote_url]
#
# Examples:
#   ./init_repo.sh "Zhang San" "12345678+zhangsan@users.noreply.github.com"
#   ./init_repo.sh "Zhang San" "zhangsan@example.org" "https://github.com/user/repo.git"
#
# The first two arguments set the identity for THIS repository only (--local).
# The optional third argument sets the GitHub remote and pushes main + tag v1.0.
# DOI creation on Zenodo is intentionally NOT automated: it requires your account.
set -eu
cd "$(dirname "$0")"

NAME="${1:-}"
EMAIL="${2:-}"
REMOTE="${3:-}"

# Fall back to existing git config if arguments are omitted.
if [ -z "$NAME" ]; then NAME="$(git config user.name 2>/dev/null || true)"; fi
if [ -z "$EMAIL" ]; then EMAIL="$(git config user.email 2>/dev/null || true)"; fi

if [ -z "$NAME" ] || [ -z "$EMAIL" ]; then
  echo "ERROR: git identity not set." >&2
  echo 'Run: ./init_repo.sh "<your name>" "<your email>" [remote_url]' >&2
  echo 'Example: ./init_repo.sh "Zhang San" "12345678+zhangsan@users.noreply.github.com"' >&2
  exit 1
fi

# Initialize first: a repo-local identity can only be written inside a repo.
[ -d .git ] || git init

# Identity local to this repository; does not touch the user's global config.
git config user.name "$NAME"
git config user.email "$EMAIL"
echo "identity: $NAME <$EMAIL> (local to this repo)"

git add .
git commit -m "HIV CAR dual-footprint analysis v1.0"
git tag v1.0

echo "commit: $(git rev-parse HEAD)"
echo "tag: v1.0"

if [ -n "$REMOTE" ]; then
  if git remote get-url origin >/dev/null 2>&1; then
    git remote set-url origin "$REMOTE"
  else
    git remote add origin "$REMOTE"
  fi
  git branch -M main
  git push -u origin main
  git push origin v1.0
  echo "pushed to: $REMOTE"
fi

echo "Next (author): create a release on GitHub, then archive on Zenodo to obtain a DOI."
echo "See git与公开仓库操作指南.md for the step-by-step walkthrough."
