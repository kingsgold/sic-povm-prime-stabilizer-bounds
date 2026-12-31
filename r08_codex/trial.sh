#!/bin/bash
set -euo pipefail
g++ -std=c++17 -Wall -Wextra -Werror -march=native -O3 lift.cpp -o build/lift
build/lift 31 5 0 4 4 -1
build/lift 43 7 0 4 3 -1
build/lift 67 11 0 3 3 -1
build/lift 79 13 0 3 3 -1
build/lift 103 1 0 3 3 0
build/lift 67 1 0 4 3 0
build/lift 79 1 0 4 3 0
echo 'starting batch'
bash build/batch.sh
build/lift 43 1 0 4 4 0
