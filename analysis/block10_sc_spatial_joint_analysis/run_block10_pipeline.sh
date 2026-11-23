#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

find_project_root() {
  local starts=("${LIHC_PROJECT_ROOT:-}" "$(pwd)" "${SCRIPT_DIR}")
  local start cur parent
  for start in "${starts[@]}"; do
    [[ -z "${start}" ]] && continue
    if [[ -d "${start}" ]]; then
      cur="$(cd "${start}" && pwd)"
    else
      cur="$(cd "$(dirname "${start}")" && pwd)"
    fi
    while true; do
      if [[ -d "${cur}/analysis" && -d "${cur}/data" ]]; then
        echo "${cur}"
        return 0
      fi
      parent="$(dirname "${cur}")"
      [[ "${parent}" == "${cur}" ]] && break
      cur="${parent}"
    done
  done
  return 1
}

if ! ROOT_DIR="$(find_project_root)"; then
  echo "Cannot locate project root." >&2
  exit 1
fi

ENV_PYTHON="${BLOCK10_CELL2LOCATION_PYTHON:-${ROOT_DIR}/.envs/cell2location/bin/python}"
if [[ ! -x "${ENV_PYTHON}" && -x "envs/cell2location/bin/python" ]]; then
  ENV_PYTHON="envs/cell2location/bin/python"
fi
if [[ ! -x "${ENV_PYTHON}" && -x "envs/cell2loc_env311/bin/python" ]]; then
  ENV_PYTHON="envs/cell2loc_env311/bin/python"
fi

if [[ ! -x "${ENV_PYTHON}" ]]; then
  echo "Missing cell2location Python environment: ${ENV_PYTHON}" >&2
  echo "Create it with: mamba create -y -p ${ROOT_DIR}/.envs/cell2location python=3.11 pip" >&2
  echo "Then install: ${ENV_PYTHON} -m pip install cell2location==0.1.5" >&2
  exit 1
fi

BLOCK10_REBUILD_REFERENCE="${BLOCK10_REBUILD_REFERENCE:-1}" Rscript "${SCRIPT_DIR}/run_block10_prepare_reference.R"
BLOCK10_CELL2LOCATION_PYTHON="${ENV_PYTHON}" "${ENV_PYTHON}" "${SCRIPT_DIR}/run_block10_cell2location_all_samples.py"
BLOCK10_CELL2LOCATION_PYTHON="${ENV_PYTHON}" "${ENV_PYTHON}" "${SCRIPT_DIR}/run_block10_make_publication_figure.py"
