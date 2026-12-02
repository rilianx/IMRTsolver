#!/bin/bash
exec python3 "$(dirname "$0")/target-runner.py" gs "$@"
