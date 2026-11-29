#!/usr/bin/env bash
# Download the data for the Greenwald et al. 2024 (Cell) reproduction into ./data (never committed).
# Sources: Zenodo record 12624860 (Visium archives, CC BY 4.0) and the authors' Inputs.zip on Google Drive.
# Needs: curl, python3, md5sum, tar, unzip, and `pip install gdown` for Inputs.zip.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/zenodo && cd data

# 1. List the Zenodo record (names, sizes, md5) before downloading anything
curl -sSL https://zenodo.org/api/records/12624860 -o zenodo_record.json
python3 - <<'PY' > zenodo_files.tsv
import json
for f in json.load(open("zenodo_record.json"))["files"]:
    print(f["key"], f["size"], f["checksum"], sep="\t")
PY

# 2. Only the Visium archives (GBM_*, IDHm_*) and two description files; skip ~24 GB of CODEX images
grep -E "^(GBM_|IDHm_|visium_dataset_description\.csv|readme_CODEX\.txt)" zenodo_files.tsv | cut -f1 > needed.txt
while read -r f; do
  [ -s "zenodo/$f" ] || curl -sSL --retry 5 -C - -o "zenodo/$f" "https://zenodo.org/records/12624860/files/${f}?download=1"
done < needed.txt

# 3. Verify checksums
grep -F -f needed.txt zenodo_files.tsv | awk -F'\t' '{sub(/^md5:/, "", $3); print $3 "  zenodo/" $1}' > needed.md5
md5sum -c --quiet needed.md5 && echo "Zenodo checksums OK"

# 4. Authors' Inputs.zip (6.07 GB). Google Drive may refuse it for up to 24 h after heavy use; retry later if so.
if [ ! -d Inputs ]; then
  [ -s Inputs.zip ] || gdown 1YFOwEDFLpyxG6WX243FNA7lnrVSaiVL- -O Inputs.zip
  # Unpack only what the analysis reads (~15 MB of 7.9 GB)
  unzip -q -o Inputs.zip 'Inputs/general/GBM_samples.txt' 'Inputs/general/visium_metadata.csv' \
        'Inputs/general/GBM_data/*/outs/spatial/tissue_positions_list.csv' \
        'Inputs/MP/mp_assign_124/*' 'Inputs/MP/clean_spatial_gbm_metaprograms_124.rds' \
        'Inputs/Spatial_coh_zones/final_zones.rds' 'Inputs/Spatial_coh_zones/sc_windows/*' 'Inputs/CNA/mal_lev.rds'
  echo "Unpacked. You can delete Inputs.zip now to free 6 GB."
fi

# 5. Unpack the Zenodo Visium archives (one folder per sample; GBM_zh1019inf is a zip)
mkdir -p unpacked
for f in zenodo/*.tar.gz; do n=$(basename "$f" .tar.gz); mkdir -p "unpacked/$n"; tar -xzf "$f" -C "unpacked/$n"; done
mkdir -p unpacked/GBM_ZH1019inf && unzip -q -o zenodo/GBM_zh1019inf.zip -d unpacked/GBM_ZH1019inf
find unpacked -name '._*' -delete
echo "Done. Next: Rscript R/00_export_inputs.R"
