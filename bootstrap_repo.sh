#!/bin/bash
# bootstrap_repo.sh -- turn this directory into a PRIVATE GitHub repo.
# Run once, from your own machine, where gh is logged in as you.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
NAME=${1:-cs-complex-setup}

command -v git >/dev/null || { echo "ERROR: git not found" >&2; exit 1; }
command -v gh  >/dev/null || { echo "ERROR: gh not found. brew install gh" >&2; exit 1; }
gh auth status >/dev/null 2>&1 || { echo "ERROR: run 'gh auth login' first" >&2; exit 1; }

if [[ -d .git ]]; then
  echo "git repo already initialised here"
else
  git init -q
  git add .
  git -c user.useConfigOnly=false commit -q -m "CS complex setup pipeline

Remaps docked/predicted CS and DS glycans and the PAPS cofactor onto stored
CHARMM topologies, so CHARMM-GUI is only needed when the substrate chemistry
changes rather than once per structure. Includes the substrate template
library, a screening tool, and a one-command GROMACS setup driver."
  echo "created initial commit"
fi

echo "creating PRIVATE repo '$NAME' and pushing ..."
gh repo create "$NAME" --private --source=. --remote=origin --push

echo ""
echo "Done. Share with your undergrads by adding them as collaborators:"
echo "  gh repo view --web"
echo "  # Settings -> Collaborators -> Add people"
echo ""
echo "They then run:"
echo "  gh repo clone \$(gh api user --jq .login)/$NAME"
echo "  cd $NAME && ./install.sh && conda activate cs-setup && ./run_tests.sh"
