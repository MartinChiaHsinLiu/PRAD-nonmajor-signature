#!/usr/bin/env bash
# Compare the downloaded files with the md5 of the files used in the paper (download/checksums.md5).
# A mismatch means the provider has updated the file since our download (cBioPortal datahub archives and the UCSC Xena hub are not
# versioned); the analysis may then give slightly different numbers. ICGC: md5 of the uncompressed merged content.
C=$(cd "$(dirname "$0")" && pwd)/checksums.md5
cd "${PRAD_DATA:-data}/raw" || exit 1
ok=0; bad=0; miss=0
while read -r md5 f; do
    if [[ $f == *"(uncompressed content)" ]]; then p=${f%(uncompressed content)}; [[ -f $p ]] && got=$(zcat "$p" | md5sum | cut -d' ' -f1) || got=""
    else p=$f; [[ -f $p ]] && got=$(md5sum "$p" | cut -d' ' -f1) || got=""; fi
    if [[ -z $got ]]; then echo "MISSING  $p"; miss=$((miss+1)); elif [[ $got == "$md5" ]]; then ok=$((ok+1)); else echo "DIFFERENT $p"; bad=$((bad+1)); fi
done < "$C"
echo "md5 check: $ok identical, $bad different, $miss missing"
