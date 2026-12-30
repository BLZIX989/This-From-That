#!/usr/bin/env bash
set -euo pipefail

lake update
lake exe cache get
lake build
lake env lean Main.lean
