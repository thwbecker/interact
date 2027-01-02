#!/bin/bash
# byte comparison of two run directories (log and timing files left out)
for f in $(cd $1; ls | grep -v log); do cmp -s $1/$f $2/$f && s=same || s=DIFF; echo "$s $f"; done | sort | awk '{c[$1]++; if($1=="DIFF")print} END{for(i in c) print i,c[i]}'
