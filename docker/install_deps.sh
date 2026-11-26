#!/bin/bash

set -e

# get uv
wget -qO- https://astral.sh/uv/install.sh | sh
source ~/.local/bin/env

uv python install 3.12

uv venv --python 3.12 .virtualenvs/patRoon-TIMSCONVERT
# NOTE: use fork that doesn't unnecessarily need Qt for CLI
uv pip install --python .virtualenvs/patRoon-TIMSCONVERT/bin/python "git+https://github.com/rickhelmus/timsconvert@no_qt"

uv venv --python 3.12 .virtualenvs/patRoon-C3SDB
uv pip install --python .virtualenvs/patRoon-C3SDB/bin/python "git+https://github.com/dylanhross/c3sdb"
