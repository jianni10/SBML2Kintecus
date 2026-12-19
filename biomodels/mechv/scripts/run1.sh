#!/bin/bash
# run1.sh PACKFILE OUTDIR CAP
id=$(basename $1 .kintpack); d=$2/$id; rm -rf $d; mkdir -p $d
python3 /home/claude/mechv2/deck.py $1 $d > $d/deck.log 2>&1
cd $d; s=$(date +%s.%N)
script -qfc "timeout ${3:-600} /usr/lib/wine/wine64 /home/claude/kin/Kintecus_build_20261214c_linprog.exe -ig:mass -MECHV" /dev/null > console.log 2>&1
echo "$(echo "$(date +%s.%N) - $s" | bc)" > secs.txt
rm -f CONC.TXT
