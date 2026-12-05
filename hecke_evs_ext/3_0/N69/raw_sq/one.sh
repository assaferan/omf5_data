#!/bin/bash
# sq.sh N p: T(p) and T(p,2) for the Euler factors at 29 <= p < 100 (same omf5 as one.sh)
N=$1; p=$2
mkdir -p ~/omf5b/ev40/N${N}sq; cd ~/omf5b/ev40/N${N}sq
/usr/bin/time -f "p=$p wall=%e mem=%MKB" ~/omf5b/omf5/src/omf5 -genus=../qf5plain.txt -disc=$N -format=GG -p=$p -square > q$p.tmp 2> q$p.err && mv q$p.tmp q$p.txt
