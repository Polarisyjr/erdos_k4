#!/bin/bash
# Round 9a batch 2: feasible-only annealing (lambda huge => 2+2-creating moves rejected), various inits.
cd "$(dirname "$0")"
OUT=round9a_out
export LAM0=10000 LAM1=10000 T0=1.5 T1=0.05
for q in 5 7 9 11 13; do
  if [ $q -le 9 ]; then S=240; else S=600; fi
  ths="2 3 $(( (q+3)/4 ))"
  for th in $(echo $ths | tr ' ' '\n' | sort -nu); do
    for seed in 11 12; do
      ./round9a_rich_search $q $seed $S free $th $OUT/q${q}_t${th}_feasnone_s${seed}.txt none > $OUT/q${q}_t${th}_feasnone_s${seed}.log &
    done
    ./round9a_rich_search $q 13 $S free $th $OUT/q${q}_t${th}_feasls_s13.txt linestar > $OUT/q${q}_t${th}_feasls_s13.log &
    ./round9a_rich_search $q 14 $S free $th $OUT/q${q}_t${th}_feasfs_s14.txt fibrestar > $OUT/q${q}_t${th}_feasfs_s14.log &
    ./round9a_rich_search $q 15 $S einv $th $OUT/q${q}_t${th}_feaseinv_s15.txt none > $OUT/q${q}_t${th}_feaseinv_s15.log &
  done
done
wait
