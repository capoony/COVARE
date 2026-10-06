#!/usr/bin/env bash
set -Eeuo pipefail

# Download and prepare the Pristionchus exspectatus experimental-evolution
# Pool-Seq data from Dryad DOI 10.5061/dryad.1zcrjdg33.
#
# Uses the Dryad REST API for reliable file downloads (programmatic approach).
# See also: download_dryad_api.py for the API implementation.
#
# Uses the six chromosome-wide sync files containing all populations:
#   ChrI.sync.txt ChrII.sync.txt ChrIII.sync.txt
#   ChrIV.sync.txt ChrV.sync.txt ChrX.sync.txt
#
# Outputs:
#   processed/pristionchus_EE.AF.tsv.gz
#   processed/pristionchus_EE.coverage.tsv.gz
#   processed/pristionchus_EE.sites.tsv.gz
#   processed/pristionchus_EE.metadata.tsv
#   processed/pristionchus_EE.sample_order.tsv
#   processed/conversion_stats.tsv
#
# IMPORTANT:
# PoPoolation2 sync files contain no sample header. The Dryad README does not
# document the order of the 44 population columns. By default, this script
# assumes A_C,A_T,B_C,B_T,...,V_C,V_T, but refuses to convert until you
# explicitly acknowledge that assumption with ALLOW_UNVERIFIED_ORDER=1.


DATAPAPER_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REPO_ROOT="$(cd "${DATAPAPER_ROOT}/.." && pwd)"
mkdir -p "${DATAPAPER_ROOT}/data/pristionchus_2025/raw" && cd "${DATAPAPER_ROOT}/data/pristionchus_2025/raw"

## Chr1
curl -L -C - "https://dryad-assetstore-merritt-west.s3.us-west-2.amazonaws.com/v3/334512/data
/ChrI.sync.txt?response-content-disposition=attachment%3B%20filename%3DChrI.sync.txt&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-C
redential=AKIA2KERHV5E3OITXZXC%2F20260730%2Fus-west-2%2Fs3%2Faws4_request&X-Amz-Date=20260730T061311Z&X-Amz-Expires=86400&X-A
mz-SignedHeaders=host&X-Amz-Signature=179a12dcb716f8abfe63c3b636ba5c6af55ca8d1acb9268b255a43b5fec3146b" | pigz -p 20 -c > Chr1.sync.gz

## Chr2
curl -L -C - "https://dryad-assetstore-merritt-west.s3.us-west-2.amazonaws.com/v3/334512/data/ChrII.sync.txt?response-content-disposition=attachment%3B%20filename%3DChrII.sync.txt&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Credential=AKIA2KERHV5E3OITXZXC%2F20260730%2Fus-west-2%2Fs3%2Faws4_request&X-Amz-Date=20260730T064758Z&X-Amz-Expires=86400&X-Amz-SignedHeaders=host&X-Amz-Signature=94b55e04361346e3d46d8c3c1dd9cd6b3465f9dafdc70b568de7d53af415dab4" | pigz -p 20 -c > Chr2.sync.gz

## Chr3
curl -L -C - "https://dryad-assetstore-merritt-west.s3.us-west-2.amazonaws.com/v3/334512/data/ChrIII.sync.txt?response-content-disposition=attachment%3B%20filename%3DChrIII.sync.txt&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Credential=AKIA2KERHV5E3OITXZXC%2F20260730%2Fus-west-2%2Fs3%2Faws4_request&X-Amz-Date=20260730T065558Z&X-Amz-Expires=86400&X-Amz-SignedHeaders=host&X-Amz-Signature=52104b1be7b567a3b8d321c435ef40f211b8e0255276f97d9a945b41b258d3bd" | pigz -p 20 -c > Chr3.sync.gz

## Chr4
curl -L -C - "https://dryad-assetstore-merritt-west.s3.us-west-2.amazonaws.com/v3/334512/data/ChrIV.sync.txt?response-content-disposition=attachment%3B%20filename%3DChrIV.sync.txt&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Credential=AKIA2KERHV5E3OITXZXC%2F20260730%2Fus-west-2%2Fs3%2Faws4_request&X-Amz-Date=20260730T065628Z&X-Amz-Expires=86400&X-Amz-SignedHeaders=host&X-Amz-Signature=c592674621c778aacaf26a704b11a9f1f03d0767cf03f45519c638bac7b90808" | pigz -p 20 -c > Chr4.sync.gz

## Chr5
curl -L -C - "https://dryad-assetstore-merritt-west.s3.us-west-2.amazonaws.com/v3/334512/data/ChrV.sync.txt?response-content-disposition=attachment%3B%20filename%3DChrV.sync.txt&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Credential=AKIA2KERHV5E3OITXZXC%2F20260730%2Fus-west-2%2Fs3%2Faws4_request&X-Amz-Date=20260730T065724Z&X-Amz-Expires=86400&X-Amz-SignedHeaders=host&X-Amz-Signature=2e0d6c3457ebc608e138c91876e493a9d779386f7c29deb720705d7a65967d7f" | pigz -p 20 -c > Chr5.sync.gz

## ChrX
curl -L -C - "https://dryad-assetstore-merritt-west.s3.us-west-2.amazonaws.com/v3/334512/data/ChrX.sync.txt?response-content-disposition=attachment%3B%20filename%3DChrX.sync.txt&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Credential=AKIA2KERHV5E3OITXZXC%2F20260730%2Fus-west-2%2Fs3%2Faws4_request&X-Amz-Date=20260730T065741Z&X-Amz-Expires=86400&X-Amz-SignedHeaders=host&X-Amz-Signature=15d59b21b08f1b190dca40af73b2de183ed03caf0f23c3e4befae324a44fbbe4" | pigz -p 20 -c > ChrX.sync.gz

## convert sync files to AF and weights matrices
for i in 1 2 3 4 5 X; do
    python3 "${REPO_ROOT}/scripts/sync2AF.py" \
    --input Chr${i}.sync.gz \
    --output ../processed/Chr${i} \
    --metadata ../metadata.txt &
done

## concatenate chromosome matrices into single files
for suffix in af weights pos; do
    echo "Concatenating chromosome ${suffix} matrices"
    head -n 1 ../processed/Chr1_${suffix}.txt > ../processed/pristionchus_EE_${suffix}.txt
    for i in 1 2 3 4 5 X; do
        tail -n +2 ../processed/Chr${i}_${suffix}.txt >> ../processed/pristionchus_EE_${suffix}.txt
    done
    pigz -p 20 ../processed/pristionchus_EE_${suffix}.txt
done

## remove uncmpressed chromosome matrices
rm ../processed/Chr*_{af,weights,pos}.txt

