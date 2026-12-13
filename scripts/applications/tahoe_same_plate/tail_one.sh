#!/bin/sh
# Fetch the last 128 KB of one file of the pseudobulk differential-expression table of Tahoe-100M.
# usage: tail_one.sh <file index 0..1025>   (run inside the directory that collects the tails)
n=$(printf "%05d" "$1")
[ -s "t_$n" ] && exit 0
curl -sL --retry 4 --retry-delay 2 --max-time 120 -r -131072 -D "h_$n" -o "t_$n" \
  "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/pseudobulk_differential_expression/train-$n-of-01026.parquet"
