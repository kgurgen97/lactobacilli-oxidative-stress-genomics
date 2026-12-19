#!/bin/bash
# Global MG94xREV fit (SLAC) of one species alignment; run inside an/hyphy_check, e.g.: (cd an/hyphy_check && ../run_slac.sh hyphy recN.del)
H=$1; b=$2
$H slac --alignment $b.fasta --tree $b.nwk --samples 0 --output $b.SLAC.json > $b.log 2>&1
echo "$b done"
