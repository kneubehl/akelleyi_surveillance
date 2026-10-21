#!/usr/bin/env bash
#
# savont_12S_pipeline.sh
# Batch 12S 6F/9R ONT amplicon pipeline.
#
# Step 0 (optional): rename input subdirectories from barcode## -> barcode##_SampleName
#                    using a two-column map file, so all downstream sample labels
#                    carry both the barcode and the sample name.
#
# Per sample:  porechop  ->  cutadapt (primer-anchored, RC-aware, discard-untrimmed)
#              ->  savont asv
#
# Collects:
#   - QC table: porechop start/end-trim + middle-split counts, cutadapt minimal report
#   - merged master tables (all samples concatenated, one sample column)
#
# Usage:
#   ./savont_12S_pipeline.sh -i INPUT_DIR -o OUTPUT_DIR [-m MAP] [-c B,S] [-n] \
#                         [-t THREADS] [-s SAVONT_ENV | -S SAVONT_BIN]
#
#   -m MAP   barcode -> sample-id map: a .csv or .tsv sample sheet. Delimiter is
#            auto-detected, quoted "fields, with commas" are handled, and Excel
#            CRLF/BOM are tolerated. '#' comment lines are ignored.
#            Columns are found from the header (anything matching barcode/bc and
#            sample/alias/isolate/specimen/name/id), so extra columns are fine
#            and order does not matter. With no header, col1=barcode col2=sample.
#            Barcode values are flexible: "barcode07", "BC7", "07", "7" all match.
#            e.g.   barcode,sample_id,conc_ng_ul
#                   barcode01,OTUR_pool_A,12.4     -> barcode01_OTUR_pool_A
#                   BC2,"Amblyomma 3B, field",9.1  -> barcode02_Amblyomma_3B_field
#   -c B,S   force 1-based column numbers instead of header detection (e.g. -c 2,4).
#   -n       dry run: show the planned renames and exit without running anything.
#   -s ENV   conda env holding savont: env name or full prefix path
#            (default: savont0.7.0). Only savont runs from this env; porechop
#            and cutadapt come from the environment you launch the script in.
#   -S BIN   explicit path to a savont executable (overrides -s).
#
# INPUT_DIR holds one subdirectory per sample; each subdir contains one or more
# .fastq.gz / .fq.gz / .fastq / .fq files (e.g. dorado/barcoder demux output).
# The subdirectory name is used as the sample name.

set -uo pipefail

# ---------- defaults ----------
THREADS=40
PRIMERS="CAAACTGGGATTAGATAC...CTAGAGGAGCCTGTTCT" 
ERR=0.1
INPUT=""
OUTPUT=""
MAP=""
COLSPEC=""
DRYRUN=0
SAVONT_ENV="savont0.7.0"
SAVONT_BIN=""
SAVONT_PREFIX=""

usage() {
    # print the header comment block (everything after the shebang up to the first non-# line)
    awk 'NR==1{next} /^#/{sub(/^# ?/,""); print; next} {exit}' "$0"
    exit 1
}

while getopts ":i:o:t:m:c:s:S:nh" opt; do
    case "$opt" in
        i) INPUT="$OPTARG" ;;
        o) OUTPUT="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        m) MAP="$OPTARG" ;;
        c) COLSPEC="$OPTARG" ;;
        s) SAVONT_ENV="$OPTARG" ;;
        S) SAVONT_BIN="$OPTARG" ;;
        n) DRYRUN=1 ;;
        h) usage ;;
        :) echo "Option -$OPTARG needs a value" >&2; usage ;;
        *) echo "Unknown option: -$OPTARG" >&2; usage ;;
    esac
done

[[ -z "$INPUT"  ]] && { echo "ERROR: -i INPUT_DIR is required"  >&2; usage; }
[[ -z "$OUTPUT" ]] && { echo "ERROR: -o OUTPUT_DIR is required" >&2; usage; }
[[ -d "$INPUT"  ]] || { echo "ERROR: input dir not found: $INPUT" >&2; exit 1; }
[[ -n "$COLSPEC" && -z "$MAP" ]] && { echo "ERROR: -c requires -m" >&2; usage; }
[[ -n "$MAP" && ! -f "$MAP" ]] && { echo "ERROR: map file not found: $MAP" >&2; exit 1; }

# resolve_savont -> sets SAVONT_BIN and SAVONT_PREFIX from -S or the conda env in -s
resolve_savont() {
    if [[ -n "$SAVONT_BIN" ]]; then
        [[ -x "$SAVONT_BIN" ]] || { echo "ERROR: savont binary not executable: $SAVONT_BIN" >&2; exit 1; }
        SAVONT_PREFIX="$(cd "$(dirname "$SAVONT_BIN")/.." && pwd)"
        return
    fi

    local prefix="" mgr
    if [[ "$SAVONT_ENV" == */* ]]; then
        prefix="${SAVONT_ENV%/}"                      # given as a full prefix path
    else
        for mgr in conda mamba micromamba; do
            command -v "$mgr" >/dev/null 2>&1 || continue
            # env list rows: "name  [*]  /path/to/prefix"  -> match name, take last field
            prefix=$("$mgr" env list 2>/dev/null \
                     | awk -v e="$SAVONT_ENV" '$1==e {print $NF; exit}')
            [[ -n "$prefix" ]] && break
        done
    fi

    [[ -n "$prefix" && -d "$prefix" ]] || {
        echo "ERROR: conda env '$SAVONT_ENV' not found (try -s /full/prefix/path or -S /path/to/savont)" >&2
        exit 1; }
    [[ -x "$prefix/bin/savont" ]] || {
        echo "ERROR: no savont executable in $prefix/bin" >&2; exit 1; }

    SAVONT_PREFIX="$prefix"
    SAVONT_BIN="$prefix/bin/savont"
}

# run_savont ARGS... -> savont with its env's bin/ first on PATH (for any helpers it calls)
run_savont() {
    PATH="$SAVONT_PREFIX/bin:$PATH" "$SAVONT_BIN" "$@"
}

if [[ "$DRYRUN" -eq 0 ]]; then
    for tool in porechop cutadapt; do
        command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: '$tool' not on PATH" >&2; exit 1; }
    done
    resolve_savont
fi

# ---------- output layout ----------
PER_SAMPLE="$OUTPUT/per_sample"
QC="$OUTPUT/qc"
LOGS="$QC/logs"
mkdir -p "$PER_SAMPLE" "$QC" "$LOGS"

QC_SUMMARY="$QC/qc_summary.tsv"
CA_REPORT="$QC/cutadapt_minimal_report.tsv"
RENAME_LOG="$QC/rename_map.tsv"
RUN_LOG="$QC/run.log"

printf 'sample\ttotal_reads\tstart_trimmed\tend_trimmed\tmiddle_split\tcutadapt_in\tcutadapt_out\tcutadapt_discarded\tstatus\n' > "$QC_SUMMARY"
: > "$CA_REPORT"
: > "$RUN_LOG"

log() { echo "[$(date +%H:%M:%S)] $*" | tee -a "$RUN_LOG" >&2 ; }

# ---------- barcode -> sample-name renaming ----------
declare -A NAMEMAP    # "07" -> "OTUR_pool_A"

# norm_barcode STRING -> zero-padded 2-digit barcode number, or "" if none
norm_barcode() {
    local s d
    s="${1//[[:space:]]/}"
    d="${s//[^0-9]/}"
    [[ -z "$d" ]] && { echo ""; return; }
    printf '%02d' "$((10#$d))"
}

# sanitize_name STRING -> filesystem/awk-safe token
sanitize_name() {
    printf '%s' "$1" \
        | tr -c 'A-Za-z0-9._-' '_' \
        | sed -e 's/_\{2,\}/_/g' -e 's/^[._-]*//' -e 's/[._-]*$//'
}

# clean_line RAWLINE -> strip CR and UTF-8 BOM
clean_line() {
    local s="${1%$'\r'}"
    s="${s#$'\xef\xbb\xbf'}"
    printf '%s' "$s"
}

# split_line LINE DELIM -> fills global array FIELDS, honouring "quoted, fields"
split_line() {
    local line="$1" delim="$2" cur="" inq=0 c i
    FIELDS=()
    for (( i=0; i<${#line}; i++ )); do
        c="${line:i:1}"
        if [[ "$c" == '"' ]]; then
            if (( inq )) && [[ "${line:i+1:1}" == '"' ]]; then
                cur+='"'; i=$((i+1))                  # escaped "" inside a quoted field
            else
                inq=$(( 1 - inq ))
            fi
        elif [[ "$c" == "$delim" && "$inq" -eq 0 ]]; then
            FIELDS+=("$cur"); cur=""
        else
            cur+="$c"
        fi
    done
    FIELDS+=("$cur")
}

# sniff_delim FILE -> tab if the first usable line contains one, else comma
sniff_delim() {
    local line
    while IFS= read -r line || [[ -n "$line" ]]; do
        line="$(clean_line "$line")"
        [[ -z "${line//[[:space:]]/}" ]] && continue
        [[ "${line:0:1}" == "#" ]] && continue
        if [[ "$line" == *$'\t'* ]]; then printf '\t'; else printf ','; fi
        return
    done < "$1"
    printf ','
}

# resolve_cols -> from header row in FIELDS, set BC_COL / SM_COL (1-based, 0 = not found)
resolve_cols() {
    local i lc
    BC_COL=0; SM_COL=0
    for i in "${!FIELDS[@]}"; do
        lc="$(printf '%s' "${FIELDS[$i]}" | tr 'A-Z' 'a-z' | tr -cd 'a-z0-9')"
        if [[ "$BC_COL" -eq 0 && "$lc" =~ (barcode|^bc$|^bcid$|^bcnum|^bcno) ]]; then
            BC_COL=$((i+1)); continue
        fi
        if [[ "$SM_COL" -eq 0 && "$lc" =~ (sample|alias|isolate|specimen|^name$|^id$|^label$) ]]; then
            SM_COL=$((i+1))
        fi
    done
}

load_namemap() {
    local line key nm n=0 delim first=1 hdr=""
    local -a FIELDS

    delim="$(sniff_delim "$MAP")"
    [[ "$delim" == $'\t' ]] && log "  map delimiter: tab" || log "  map delimiter: comma"

    if [[ -n "$COLSPEC" ]]; then
        BC_COL="${COLSPEC%%[,:]*}"; SM_COL="${COLSPEC##*[,:]}"
        [[ "$BC_COL" =~ ^[0-9]+$ && "$SM_COL" =~ ^[0-9]+$ ]] || {
            log "ERROR: -c expects two 1-based column numbers, e.g. -c 2,4"; exit 1; }
        log "  using columns (forced): barcode=col$BC_COL sample=col$SM_COL"
    else
        BC_COL=0; SM_COL=0
    fi

    while IFS= read -r line || [[ -n "$line" ]]; do
        line="$(clean_line "$line")"
        [[ -z "${line//[[:space:]]/}" ]] && continue       # blank
        [[ "${line:0:1}" == "#" ]] && continue             # comment
        split_line "$line" "$delim"

        # first usable row: try to read it as a header unless -c was given
        if [[ "$first" -eq 1 ]]; then
            first=0
            if [[ -z "$COLSPEC" ]]; then
                resolve_cols
                # a real header cell has no digits ("Barcode"); a data cell does ("barcode01")
                if [[ "$BC_COL" -gt 0 && "$SM_COL" -gt 0 && ! "${FIELDS[$((BC_COL-1))]}" =~ [0-9] ]]; then
                    hdr="${FIELDS[$((BC_COL-1))]} / ${FIELDS[$((SM_COL-1))]}"
                    log "  header found: barcode=col$BC_COL sample=col$SM_COL  ($hdr)"
                    continue                                # header row consumed
                fi
                # no header: keep any barcode-looking column we spotted, else assume col1/col2
                if [[ "$BC_COL" -gt 0 ]]; then
                    [[ "$SM_COL" -eq 0 || "$SM_COL" -eq "$BC_COL" ]] && SM_COL=$((BC_COL+1))
                else
                    BC_COL=1; SM_COL=2
                fi
                log "  no header row; using col$BC_COL=barcode, col$SM_COL=sample (override with -c)"
            fi
        fi

        key="$(norm_barcode "${FIELDS[$((BC_COL-1))]:-}")"
        [[ -z "$key" ]] && continue
        nm="$(sanitize_name "${FIELDS[$((SM_COL-1))]:-}")"
        [[ -z "$nm" ]] && { log "  WARNING: barcode$key has an empty sample id, skipping"; continue; }

        if [[ -n "${NAMEMAP[$key]:-}" && "${NAMEMAP[$key]}" != "$nm" ]]; then
            log "  WARNING: barcode$key mapped twice ('${NAMEMAP[$key]}' vs '$nm'); keeping the first"
            continue
        fi
        NAMEMAP["$key"]="$nm"
        n=$((n+1))
    done < "$MAP"

    log "Loaded $n barcode->sample mappings from $MAP"
    [[ "$n" -eq 0 ]] && { log "ERROR: no usable rows in $MAP"; exit 1; }
    return 0
}

rename_subdirs() {
    local subdir base key nm target seen_keys=() k
    local n_ren=0 n_same=0 n_skip=0

    printf 'old_dir\tnew_dir\taction\n' > "$RENAME_LOG"

    for subdir in "$INPUT"/*/; do
        [[ -d "$subdir" ]] || continue
        subdir="${subdir%/}"
        base="$(basename "$subdir")"

        key="$(norm_barcode "${base%%_*}")"
        if [[ -z "$key" ]]; then
            log "  $base: no barcode number in name, leaving as-is"
            printf '%s\t%s\tNO_BARCODE\n' "$base" "$base" >> "$RENAME_LOG"
            n_skip=$((n_skip+1))
            continue
        fi

        nm="${NAMEMAP[$key]:-}"
        if [[ -z "$nm" ]]; then
            log "  $base: barcode$key not in map, leaving as-is"
            printf '%s\t%s\tUNMAPPED\n' "$base" "$base" >> "$RENAME_LOG"
            n_skip=$((n_skip+1))
            continue
        fi
        seen_keys+=("$key")

        target="barcode${key}_${nm}"
        if [[ "$base" == "$target" ]]; then
            printf '%s\t%s\tALREADY_NAMED\n' "$base" "$target" >> "$RENAME_LOG"
            n_same=$((n_same+1))
            continue
        fi
        if [[ -e "$INPUT/$target" ]]; then
            log "  $base -> $target : target already exists, skipping"
            printf '%s\t%s\tTARGET_EXISTS\n' "$base" "$target" >> "$RENAME_LOG"
            n_skip=$((n_skip+1))
            continue
        fi

        if [[ "$DRYRUN" -eq 1 ]]; then
            log "  [dry-run] $base -> $target"
            printf '%s\t%s\tWOULD_RENAME\n' "$base" "$target" >> "$RENAME_LOG"
            n_ren=$((n_ren+1))
        elif mv -- "$subdir" "$INPUT/$target"; then
            log "  $base -> $target"
            printf '%s\t%s\tRENAMED\n' "$base" "$target" >> "$RENAME_LOG"
            n_ren=$((n_ren+1))
        else
            log "  $base -> $target : mv FAILED"
            printf '%s\t%s\tRENAME_FAILED\n' "$base" "$target" >> "$RENAME_LOG"
            n_skip=$((n_skip+1))
        fi
    done

    # barcodes present in the map but with no matching subdirectory
    for k in "${!NAMEMAP[@]}"; do
        if [[ ! " ${seen_keys[*]:-} " == *" $k "* ]]; then
            log "  NOTE: barcode$k (${NAMEMAP[$k]}) in map but no matching subdirectory"
        fi
    done

    if [[ "$DRYRUN" -eq 1 ]]; then
        log "Rename pass (dry run): $n_ren would be renamed, $n_same already named, $n_skip skipped."
    else
        log "Rename pass: $n_ren renamed, $n_same already named, $n_skip skipped."
    fi
}

# ---------- helpers ----------

# porechop_count LOGFILE SUBSTRING  ->  "num den" (or "NA NA")
porechop_count() {
    local xy
    xy=$(grep -F "$2" "$1" | grep -oE '[0-9,]+ / [0-9,]+' | head -1 | tr -d ',')
    if [[ -z "$xy" ]]; then echo "NA NA"; else echo "${xy% / *} ${xy#* / }"; fi
}

# get_col REPORTFILE COLNAME  ->  value from data row (header-name based, version-safe)
get_col() {
    local idx
    idx=$(head -1 "$1" | tr '\t' '\n' | grep -nxF "$2" | head -1 | cut -d: -f1)
    [[ -z "$idx" ]] && { echo "NA"; return; }
    sed -n '2p' "$1" | cut -f"$idx"
}

# add_sample_col SRC DEST SAMPLE  -> prepend a 'sample' column (row 1 treated as header)
add_sample_col() {
    awk -v s="$3" 'BEGIN{FS=OFS="\t"} NR==1{print "sample",$0; next} {print s,$0}' "$1" > "$2"
}

# append_merged SRC MERGED SAMPLE  -> header once, then sample-tagged data rows
append_merged() {
    if [[ ! -f "$2" ]]; then
        awk -v s="$3" 'BEGIN{FS=OFS="\t"} NR==1{print "sample",$0} NR>1{print s,$0}' "$1" > "$2"
    else
        awk -v s="$3" 'BEGIN{FS=OFS="\t"} NR>1{print s,$0}' "$1" >> "$2"
    fi
}

# ---------- per-sample worker (returns non-zero on failure) ----------
process_sample() {
    local subdir="$1"
    local sample sdir combined pc ca creport plog asv_dir
    sample="$(basename "$subdir")"
    sdir="$PER_SAMPLE/$sample"
    mkdir -p "$sdir"

    # ---- gather + normalize input to one fq.gz ----
    combined="$sdir/${sample}.input.fq.gz"
    : > "$combined"
    local found=0 f
    while IFS= read -r f; do
        found=1
        case "$f" in
            *.gz) cat "$f"      >> "$combined" ;;
            *)    gzip -c "$f"  >> "$combined" ;;
        esac
    done < <(find "$subdir" -maxdepth 1 -type f \
                \( -name '*.fastq.gz' -o -name '*.fq.gz' -o -name '*.fastq' -o -name '*.fq' \) \
                | sort)
    if [[ "$found" -eq 0 ]]; then
        log "  $sample: no fastq found, skipping"
        printf '%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNO_INPUT\n' "$sample" >> "$QC_SUMMARY"
        return 1
    fi

    # ---- porechop ----
    plog="$LOGS/${sample}_porechop.log"
    pc="$sdir/${sample}_porechop.fq.gz"
    porechop --format fastq.gz -i "$combined" -o "$pc" -t "$THREADS" > "$plog" 2>&1
    if [[ "${PIPESTATUS[0]}" -ne 0 || ! -s "$pc" ]]; then
        log "  $sample: porechop failed (see $plog)"
        printf '%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tPORECHOP_FAIL\n' "$sample" >> "$QC_SUMMARY"
        return 1
    fi
    local start_n total end_n _d mid_n
    read -r start_n total <<<"$(porechop_count "$plog" "trimmed from their start")"
    read -r end_n   _d    <<<"$(porechop_count "$plog" "trimmed from their end")"
    read -r mid_n   _d    <<<"$(porechop_count "$plog" "split based on middle adapters")"

    # ---- cutadapt (primer on both ends, RC-aware, discard untrimmed) ----
    creport="$LOGS/${sample}_cutadapt_report.txt"
    ca="$sdir/${sample}_cutadapt.fq.gz"
    cutadapt "$pc" -g "$PRIMERS" --rc --discard-untrimmed -e "$ERR" \
        -o "$ca" -j "$THREADS" --report minimal > "$creport" 2>>"$plog"
    if [[ "${PIPESTATUS[0]}" -ne 0 ]]; then
        log "  $sample: cutadapt failed (see $creport)"
        printf '%s\t%s\t%s\t%s\t%s\tNA\tNA\tNA\tCUTADAPT_FAIL\n' \
            "$sample" "$total" "$start_n" "$end_n" "$mid_n" >> "$QC_SUMMARY"
        return 1
    fi
    # combined cutadapt minimal report (header once + per-sample row)
    if [[ ! -s "$CA_REPORT" ]]; then
        { printf 'sample\t'; sed -n '1p' "$creport"; } > "$CA_REPORT"
    fi
    { printf '%s\t' "$sample"; sed -n '2p' "$creport"; } >> "$CA_REPORT"

    local ca_in ca_out ca_disc
    ca_in=$(get_col "$creport" "in_reads")
    ca_out=$(get_col "$creport" "out_reads")
    if [[ "$ca_in" =~ ^[0-9]+$ && "$ca_out" =~ ^[0-9]+$ ]]; then
        ca_disc=$(( ca_in - ca_out ))
    else
        ca_disc="NA"
    fi

    if [[ "$ca_out" =~ ^[0-9]+$ && "$ca_out" -eq 0 ]]; then
        log "  $sample: 0 reads passed cutadapt, skipping savont"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tNO_READS_AFTER_CUTADAPT\n' \
            "$sample" "$total" "$start_n" "$end_n" "$mid_n" "$ca_in" "$ca_out" "$ca_disc" >> "$QC_SUMMARY"
        return 1
    fi

    # ---- savont asv (from the dedicated conda env) ----
    asv_dir="$sdir/savont-asv"
    rm -rf "$asv_dir"
    run_savont asv "$ca" -o "$asv_dir" -t "$THREADS" --min-read-length 100 --max-read-length 150 \
        --low-polymorphism --log-level trace > "$LOGS/${sample}_savont_asv.log" 2>&1
    if [[ "${PIPESTATUS[0]}" -ne 0 ]]; then
        log "  $sample: savont asv failed (see ${sample}_savont_asv.log)"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tSAVONT_ASV_FAIL\n' \
            "$sample" "$total" "$start_n" "$end_n" "$mid_n" "$ca_in" "$ca_out" "$ca_disc" >> "$QC_SUMMARY"
        return 1
    fi

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tOK\n' \
        "$sample" "$total" "$start_n" "$end_n" "$mid_n" "$ca_in" "$ca_out" "$ca_disc" >> "$QC_SUMMARY"
    log "  $sample: OK"
    return 0
}

# ---------- main ----------
log "savont 12S batch | input=$INPUT | output=$OUTPUT | threads=$THREADS"
if [[ "$DRYRUN" -eq 0 ]]; then
    log "porechop : $(command -v porechop) ($(porechop --version 2>&1 | head -1))"
    log "cutadapt : $(command -v cutadapt) ($(cutadapt --version 2>&1 | head -1))"
    log "savont   : $SAVONT_BIN ($(run_savont --version 2>&1 | head -1))"
fi

if [[ -n "$MAP" ]]; then
    log "Renaming subdirectories using $MAP ..."
    load_namemap
    rename_subdirs
    log "Rename table: $RENAME_LOG"
else
    log "No -m map given; subdirectory names used as-is."
fi

if [[ "$DRYRUN" -eq 1 ]]; then
    log "Dry run requested, stopping before the pipeline."
    echo
    echo "Planned renames: $RENAME_LOG"
    exit 0
fi

n_total=0; n_ok=0; n_fail=0
for subdir in "$INPUT"/*/; do
    [[ -d "$subdir" ]] || continue
    subdir="${subdir%/}"
    n_total=$((n_total+1))
    log "Processing $(basename "$subdir") ..."
    if process_sample "$subdir"; then
        n_ok=$((n_ok+1))
    else
        n_fail=$((n_fail+1))
    fi
done

log "Done. $n_ok OK, $n_fail failed, $n_total total."
echo
echo "Outputs:"
echo "  QC summary       : $QC_SUMMARY"
echo "  cutadapt report  : $CA_REPORT"
[[ -n "$MAP" ]] && echo "  rename table     : $RENAME_LOG"
echo "  per-sample logs  : $LOGS/"