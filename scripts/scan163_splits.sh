#!/bin/bash
while read e g1 g2 g3 ms; do
  tag=e${e}_${g1}_${g2}_${g3}_m${ms}
  out=$(DUMP=/root/dmix_$tag.txt timeout 480 ${NORM_MIXED:-./norm_mixed} 163 $ms $e $g1 $g2 $g3 $RANDOM 1000000000 1e-9 2>&1)
  echo "$tag: $(echo "$out" | grep '\[' | tail -1) | cands $(echo "$out" | grep -c cand) $(echo "$out" | grep -m1 HIT)"
done < ${SPLITS:-splits.txt}
