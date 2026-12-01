#!/bin/bash
# Deploy (or update) scBrowser on WUR Posit Connect: https://shiny.wur.nl/medicago-single-cell-nodulation/
# One-time login first:  posit connect login https://shiny.wur.nl --use-device-code
# Usage: build/deploy_connect.sh            # build on the server and go live when it starts cleanly
#        build/deploy_connect.sh --draft    # upload + verify only; publish later in the Connect dashboard
# Run on a login node. The bundle is ~5.3 GB (viewer_data/expr.h5); --no-metadata makes the CLI stream it
# from a temp file instead of reading it into memory (with git metadata it is read into RAM twice).
# The password is NOT set here: it lives in the content's Vars on Connect (APP_PASSWORD).
set -euo pipefail
cd "$(dirname "$0")/.."
POSIT=${POSIT:-$(command -v posit || echo "$HOME/bin/posit")}
"$POSIT" connect deploy shiny . \
  --name shiny.wur.nl \
  --entrypoint app.app:app \
  --title "Medicago single-cell nodulation atlas" \
  --no-metadata \
  -x '_checks_*/**' -x 'checks/**' -x 'build/**' -x 'logs/**' -x '**/__pycache__' \
  -x shiny.log -x .port -x environment.yml -x README.md \
  "$@"
