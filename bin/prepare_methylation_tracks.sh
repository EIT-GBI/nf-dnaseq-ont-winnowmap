#!/usr/bin/env bash
set -euo pipefail

sample=$1
strand_tracks_enabled=$2
signed_track_enabled=$3
sixma_tracks_enabled=$4
shift 4
mkdir -p tracks
report="tracks/$sample.methylation_status.tsv"
printf 'modification\toutput\tstatus\tpositions\n' > "$report"

report_track() {
    printf '%s\t%s\t%s\t%s\n' "$mark" "$1" "$2" "$3" >> "$report"
}

filter_bed() {
    local source=$1 dest=$2 selected_code=$3 strand=$4 valid_only=$5
    gzip -cdf "$source" | awk -v code="$selected_code" -v strand="$strand" -v valid="$valid_only" '
        $4 == code && $6 == strand && (!valid || $10 > 0) {
            key = $1 SUBSEP $2 SUBSEP $3
            if (key == previous && key != repeated) {
                duplicates++
                repeated = key
            }
            previous = key
            print
            count++
        }
        END { print count + 0 > "track.count"; print duplicates + 0 > "track.duplicates" }
    ' | gzip -c > "$dest"
    if [[ $(cat track.count) == 0 ]]; then
        rm -- "$dest"
    fi
}

strand_tracks() {
    local source=$1 prefix=$2 code=$3
    local label strand count duplicates
    if [[ $strands != true ]]; then
        report_track plus disabled 0
        report_track minus disabled 0
        return
    fi
    mkdir -p "$(dirname "$prefix")"
    for label in plus minus; do
        strand=+
        if [[ $label == minus ]]; then strand=-; fi
        filter_bed "$source" "$prefix.$label.bed.gz" "$code" "$strand" 1
        count=$(cat track.count)
        duplicates=$(cat track.duplicates)
        if [[ $code == a ]] && (( duplicates > 0 )); then
            rm -- "$prefix.$label.bed.gz"
            report_track "$label" duplicate_coordinates "$duplicates"
        elif (( count > 0 )); then
            report_track "$label" ok "$count"
        else
            report_track "$label" no_valid_coverage 0
        fi
    done
}

for mark in "$@"; do
    strands=$strand_tracks_enabled
    signed=$signed_track_enabled
    case "$mark" in
        5mC) code=m; name=CpG_5mC ;;
        5hmC) code=h; name=CpG_5hmC ;;
        6mA) code=a; name=6mA ;;
    esac
    prefix="$sample.$name"
    input_folder="track_inputs/$name"
    main=combined
    source=cpg.combined.bed
    if [[ $mark == 6mA ]]; then
        main=unstranded
        source=adenine.bed
        if [[ $sixma_tracks_enabled != true ]]; then
            strands=false
            signed=false
        fi
    fi

    if ! grep -Fxq "$mark" modifications.txt || [[ ! -e $source ]]; then
        status=no_valid_coverage
        if ! grep -Fxq "$mark" modifications.txt; then status=missing_modification_tags; fi
        report_track "$main" "$status" 0
        if [[ $strands == true ]]; then
            report_track plus "$status" 0
            report_track minus "$status" 0
        fi
        if [[ $mark == 6mA && $signed == true ]]; then report_track signed_nonoverlap "$status" 0; fi
        continue
    fi

    mkdir -p "$input_folder"
    if [[ $mark != 6mA ]]; then
        mkdir -p "tracks/$name"
        retained="tracks/$name/$prefix.combined.bedmethyl.bed.gz"
        filter_bed cpg.combined.bed "$retained" "$code" '.' 0
        count=0
        if [[ -f $retained ]]; then
            filter_bed "$retained" "$input_folder/$prefix.combined.bed.gz" "$code" '.' 1
            count=$(cat track.count)
        fi
        status=ok
        if (( count == 0 )); then status=no_valid_coverage; fi
        report_track combined "$status" "$count"
        if [[ $strands == true && ! -e cpg.stranded.bed ]]; then touch cpg.stranded.bed; fi
        strand_tracks cpg.stranded.bed "$input_folder/strand_specific/$prefix" "$code"
        continue
    fi

    # Modkit emits sorted, single-base intervals. Keep both strands at their
    # original coordinates and reject any repeated interval for the main track.
    awk_script='
        function flush_site() {
            if (records > 1) {
                print chrom, start, end, records >> "duplicates.tsv"
                duplicates++
            }
            if (signed && valid == 1) {
                print signed_row | "gzip -c > signed.bed.gz"
                signed_count++
            }
            records = valid = 0
        }
        BEGIN { OFS="\t" }
        $4 == "a" && $6 ~ /^[-+]$/ {
            if (records && ($1 != chrom || $2 != start || $3 != end)) flush_site()
            chrom=$1; start=$2; end=$3; records++
            if ($10 > 0) {
                valid++
                count++
                if (signed) signed_row=$0
                print
            }
        }
        END {
            if (records) flush_site()
            print count + 0, duplicates + 0, signed_count + 0 > "adenine.counts"
            if (signed_count && close("gzip -c > signed.bed.gz")) exit 1
        }'
    printf 'chrom\tstart\tend\trecords\n' > duplicates.tsv
    gzip -cdf adenine.bed | awk -v signed="$([[ $signed == true ]] && echo 1 || echo 0)" "$awk_script" |
        gzip -c > unstranded.bed.gz
    IFS=$'\t' read -r count duplicates signed_count < adenine.counts
    if (( duplicates > 0 )); then
        gzip -c duplicates.tsv > "tracks/$sample.6mA.duplicate_coordinates.tsv.gz"
        report_track unstranded duplicate_coordinates "$duplicates"
    elif (( count > 0 )); then
        mv -- unstranded.bed.gz "$input_folder/$prefix.unstranded.bed.gz"
        report_track unstranded ok "$count"
    else
        report_track unstranded no_valid_coverage 0
    fi
    strand_tracks adenine.bed "$input_folder/strand_specific/$prefix" "$code"
    if [[ $signed == true ]]; then
        if (( signed_count > 0 )); then
            mv -- signed.bed.gz "$input_folder/$prefix.signed_nonoverlap.bed.gz"
            report_track signed_nonoverlap ok "$signed_count"
        else
            status=no_valid_coverage
            if (( count > 0 )); then status=all_sites_overlap; fi
            report_track signed_nonoverlap "$status" 0
        fi
    else
        report_track signed_nonoverlap disabled 0
    fi
    rm -f -- duplicates.tsv adenine.counts unstranded.bed.gz
done
rm -f -- track.count track.duplicates
