#!/bin/bash
# run_test.sh — Run test suite for nonlinear Teukolsky infrastructure
# Usage:
#   ./scripts/run_test.sh              # Run all tests
#   ./scripts/run_test.sh <testfile>   # Run specific test file

set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
TEST_DIR="$PROJECT_DIR/tests"

if [ $# -eq 0 ]; then
    echo "Running full test suite..."
    wolframscript -file "$TEST_DIR/run_all_tests.wl"
else
    for testfile in "$@"; do
        if [ -f "$TEST_DIR/$testfile" ]; then
            echo "Running $testfile..."
            wolframscript -file "$TEST_DIR/$testfile"
        elif [ -f "$testfile" ]; then
            echo "Running $testfile..."
            wolframscript -file "$testfile"
        else
            echo "Error: Test file not found: $testfile"
            exit 1
        fi
    done
fi
