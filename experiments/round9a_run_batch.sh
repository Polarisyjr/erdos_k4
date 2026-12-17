#!/bin/bash
# Round 9a search batch: rich-point maximisation in one Wenger copy.
cd "$(dirname "$0")"
OUT=round9a_out
mkdir -p $OUT
for q in 5 7 9 11 13; do
  if [ $q -le 9 ]; then S=180; else S=300; fi
  ths="2 3 4 $(( (q+2)/3 ))"
  for th in $(echo $ths | tr ' ' '\n' | sort -nu); do
    [ $th -gt $(( q/2 )) ] && continue
    for seed in 1 2; do
      ./round9a_rich_search $q $seed $S free $th $OUT/q${q}_t${th}_free_s${seed}.txt none > $OUT/q${q}_t${th}_free_s${seed}.log &
    done
    ./round9a_rich_search $q 3 $S free $th $OUT/q${q}_t${th}_ls_s3.txt linestar > $OUT/q${q}_t${th}_ls_s3.log &
    ./round9a_rich_search $q 4 $S einv $th $OUT/q${q}_t${th}_einv_s4.txt none > $OUT/q${q}_t${th}_einv_s4.log &
  done
done
wait
