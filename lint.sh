#!/bin/bash
set -o errexit

if [[ -z "${PYTHON:-}" ]]; then
  if [[ -n "${VIRTUAL_ENV:-}" && -x "${VIRTUAL_ENV}/bin/python" ]]; then
    PYTHON="${VIRTUAL_ENV}/bin/python"
  elif [[ -x ".venv/bin/python" ]]; then
    PYTHON=".venv/bin/python"
  else
    PYTHON="python3"
  fi
fi

PYTHON_EXE="$("${PYTHON}" -c 'import sys; print(sys.executable)')"

"${PYTHON}" -m ruff check pepdata/ tests/
echo 'Passes ruff check'

"${PYTHON}" -m ty check --error-on-warning --python "${PYTHON_EXE}" pepdata
echo 'Passes ty check'
