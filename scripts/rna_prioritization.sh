cat /Volumes/Extreme\ SSD/work_bidmc/PPMI/GI/kml/PD_20260416/de/DE_kml_PD_rna.tsv |\
 awk '{if($6 < 0.05) print}' | \
 awk '{abs=$3; if(abs<0) abs=-abs; print abs, $0}' | \
 sort -n -k1,1 | \
 tr ' ' '\t' | cut -f2 | head -100 | tr '\n' ','