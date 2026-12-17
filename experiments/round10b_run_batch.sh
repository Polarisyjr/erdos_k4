#!/bin/bash
# Round 10b search batch.  Usage: bash round10b_run_batch.sh <search-binary>
BIN=${1:-./round10b_search}
OUT=$(dirname "$0")/round10b_out
run(){ q=$1; cls=$2; K0=$3; secs=$4; init=$5; seed=$6; T=$7
  tag="q${q}_c${cls//,/}_K${K0}_${init}_s${seed}"
  T0=$T LAM=1 $BIN $q $cls $K0 $secs $seed $init $OUT/$tag.col > $OUT/$tag.log 2>&1; }
for cls in 0,1 0,1,2 0,1,2,3,4; do
  K0=3; [ "$cls" = "0,1,2,3,4" ] && K0=2
  run 5 $cls $K0 240 rand 1 0.3 & run 5 $cls $K0 240 rand 2 0.3 &
  run 5 $cls $K0 240 KC 3 0.05 & run 5 $cls $K0 240 K2 4 0.05 & run 5 $cls $K0 240 A4 5 0.05 &
done
for cls in 0,1 0,1,2 0,1,2,3,4,5,6; do
  K0=3; [ "$cls" = "0,1,2,3,4,5,6" ] && K0=2
  run 7 $cls $K0 540 rand 1 0.3 & run 7 $cls $K0 540 rand 2 0.3 &
  run 7 $cls $K0 540 KC 3 0.05 & run 7 $cls $K0 540 K2 4 0.05 & run 7 $cls $K0 540 A4 5 0.05 &
done
wait
