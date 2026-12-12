#!/bin/sh
# run hesse41_prime.py over the primes in primes.txt, two workers
cd "$(dirname "$0")/../.."
python3 -c "import ast;print('\n'.join(map(str,ast.literal_eval(open('data/hesse41/primes.txt').read()))))" | \
  xargs -P 2 -I{} sh -c '[ -f data/hesse41/mod_{}.json ] || python3 scripts/hesse41_prime.py {} 180 data/hesse41/mod_{}.json >> data/hesse41/run.log 2>&1'
