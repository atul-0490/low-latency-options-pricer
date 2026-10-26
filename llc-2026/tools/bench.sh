#!/usr/bin/env bash
# Builds policy variants and reports mean simulated profit per scorer over several seeds.
# usage: tools/bench.sh "name:-DFLAGS" ... ; env SEEDS, ARGS (nOpt nUnder steps pV volvol thr)
set -e
cd "$(dirname "$0")/.."
SEEDS=${SEEDS:-"1 2 3 4"}
ARGS=${ARGS:-"200 10 100000 0.2 0.002 0.05"}
mkdir -p /tmp/v
names=()
for spec in "$@"; do
    name=${spec%%:*}; flags=${spec#*:}
    names+=("$name")
    g++-13 -std=c++20 -O3 -I template $flags solution.cpp tools/sim.cpp -o /tmp/v/$name &
done
wait
SCORERS=${SCORERS:-"0 1 2 3 4"}
printf "%-10s" variant; for sc in $SCORERS; do printf "%14s" "scorer$sc"; done; printf "%10s\n" ns/call
for name in "${names[@]}"; do
    printf "%-10s" "$name"
    tot_ns=0; cnt=0
    for sc in $SCORERS; do
        sum=0
        for s in $SEEDS; do
            out=$(/tmp/v/$name $sc $s $ARGS)
            p=$(sed -E 's/.*profit= *([-0-9.]+).*/\1/' <<<"$out")
            n=$(sed -E 's/.*ns\/call= *([0-9.]+).*/\1/' <<<"$out")
            sum=$(awk -v a=$sum -v b=$p 'BEGIN{print a+b}')
            tot_ns=$(awk -v a=$tot_ns -v b=$n 'BEGIN{print a+b}'); cnt=$((cnt+1))
        done
        printf "%14.0f" "$(awk -v a=$sum -v n=$(wc -w <<<"$SEEDS") 'BEGIN{print a/n}')"
    done
    printf "%10.1f\n" "$(awk -v a=$tot_ns -v n=$cnt 'BEGIN{print a/n}')"
done
