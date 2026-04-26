#!/bin/bash
# Run test suite for the nonlinear Teukolsky infrastructure
# Usage:
#   ./scripts/run_test.sh              # Run all tests
#   ./scripts/run_test.sh kerr         # Run specific test suite

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
TEST_DIR="$PROJECT_DIR/tests"

if [ $# -eq 0 ]; then
    echo "Running all tests..."
    wolframscript -file "$TEST_DIR/run_all_tests.wl"
else
    test_file="$TEST_DIR/test_${1}.wl"
    if [ -f "$test_file" ]; then
        echo "Running: $test_file"
        wolframscript -file "$test_file"
    else
        echo "Test file not found: $test_file"
        echo "Available tests:"
        ls "$TEST_DIR"/test_*.wl 2>/dev/null | while read f; do
            basename "$f" .wl | sed 's/^test_/  /'
        done
        exit 1
    fi
fi
