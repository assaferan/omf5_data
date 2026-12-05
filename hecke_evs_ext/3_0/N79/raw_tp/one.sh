#!/bin/bash
N=$1; p=$2; bound=$3
cd ~/omf5b/ev40/N$N
if [ $((p*p)) -le $bound ]; then sq=-square; else sq=; fi
/usr/bin/time -f "p=$p wall=%e" ~/omf5b/omf5/src/omf5 -genus=../qf5plain.txt -disc=$N -format=GG -p=$p $sq > q$p.tmp 2> q$p.err && mv q$p.tmp q$p.txt
