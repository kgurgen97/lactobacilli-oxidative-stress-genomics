#!/bin/bash
# RELAX on one joint alignment; run inside an/relax or an/relax_bg, e.g.: (cd an/relax && ../run_relax.sh hyphy recN internal)
H=$1; g=$2; t=$3
$H relax --alignment $g.fasta --tree $g.$t.nwk --test Test --reference Reference --models Minimal --starting-points 5 --output $g.$t.RELAX.json > $g.$t.log 2>&1
echo "$g $t done"
