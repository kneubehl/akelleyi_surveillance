#!/bin/bash
# ===============================================================
#
#   Phase 1: clumpify (dedup) -> fastp -> Kraken2Uniq -> RPM + minimizer tables
#   Phase 2: MEGAHIT -> minimap2 coverage -> DIAMOND -> blob table
#
# Sample sheet (CSV, with header row):
#   sample,read1,read2[,anything_else]
#   Extra columns are ignored, so existing 4-column sheets work as-is.
# ===============================================================

# >>> Conda initialize >>>
eval "$(conda shell.bash hook)"

set -euo pipefail

# ===========================
# Usage
# ===========================
if [[ $# -lt 3 ]]; then
    cat <<'USAGE'
Usage: dna_metagenomics_kraken2uniq.sh <samples.csv> <kraken2_db> <output_dir> [phase]

  [phase]  1   = QC + Kraken2Uniq
           2   = assembly + coverage + taxonomy (slow: days at high depth)
           all = both (default). "1,2" also works.

Environment overrides (all optional):

  -- general --
  THREADS=56                  threads for most steps

  -- phase 1 --
  KRAKEN2_PATH=...            path to the k2 wrapper
  USE_DAEMON=1                keep the DB resident between samples (0 to disable)
  KRAKEN_CONFIDENCE=0.2       kraken2 --confidence
  MIN_HIT_GROUPS=3            kraken2 --minimum-hit-groups
  KEEP_KRAKEN_OUT=0           1 = write the per-read .out file (very large)
  DEDUP=clumpify              clumpify | fastp | none
  DEDUP_MODE=all              all = PCR + optical, optical = optical/tile-edge only
  DUPEDIST=50                 optical distance, only used when DEDUP_MODE=optical.
                              Platform-specific: NovaSeq X+ 50, NovaSeq 6000 12000,
                              HiSeq3000/4000 2500, MiSeq/HiSeq2500 40,
                              NextSeq 40 (also needs spany=t adjacent=t)
  CLUMPIFY_SUBS=0             0 = exact duplicates only, 2 = collapse near-dupes
  CLUMPIFY_MEM=60g            JVM heap for clumpify
  MIN_LEN=50                  fastp minimum read length
  RPM_DENOM=clean             raw | dedup | clean  (denominator for RPM)
  MIN_DISTINCT_MINIMIZERS=1000    filtered-hits threshold
  MIN_CLADE_READS=10              filtered-hits threshold
  SUMMARY_RANK=S                  rank code for filtered table + matrices

  -- phase 2 --
  MEGAHIT_MIN_CONTIG_LEN=500  --min-contig-len
  MEGAHIT_MIN_COUNT=2         --min-count. Raise to 3-5 to suppress the host
                              graph, but this also drops low-coverage targets.
  MEGAHIT_MEM=0.9             --memory (fraction of RAM, or absolute bytes)
  MEGAHIT_PRESET=             e.g. meta-large. Avoid meta-sensitive on
                              host-heavy input: it sets --min-count 1.
  DIAMOND_DB=...              clustered NR DIAMOND database (taxonomy loaded)
  DIAMOND_MODE=default        fast | default | mid-sensitive. Default mode is
                              built for hits above ~60% identity; fast for
                              ~90%+. The sensitive modes (--sensitive and up)
                              are refused: they exist for divergent homolog
                              discovery, which this pipeline is not for.
  DIAMOND_MIN_ID=70           --id: minimum amino-acid identity to report.
                              Hits below this are dropped at search time, so
                              contigs with only distant homologs fall into the
                              no-hit fasta rather than being mis-assigned.
  DIAMOND_MAX_TARGETS=5       --max-target-seqs
  DIAMOND_EVALUE=1e-25        --evalue
  DIAMOND_BLOCK=-b20.0        DIAMOND block size flag
  HOST_TAXON=Arthropoda       matched against phylum/kingdom to split host out
  MIN_NONHOST_LEN=1000        min contig length written to the non-host fasta
  KEEP_BAM=1                  0 = delete the BAM after computing coverage

  -- conda envs (blank = current env) --
  CLUMPIFY_ENV= / FASTP_ENV= / SEQKIT_ENV= / MEGAHIT_ENV= /
  MINIMAP_ENV= / DIAMOND_ENV=
  NOTE: minimap2 and samtools run in the same pipe, so MINIMAP_ENV must
  contain BOTH. Preflight checks each tool inside its configured env.
USAGE
    exit 1
fi

CSV_FILE="$(realpath "$1")"
KRAKEN_DB="$2"
OUTPUT_DIR="$(realpath "$3")"
PHASE="${4:-all}"

# ===========================
# Configuration
# ===========================
THREADS="${THREADS:-56}"

KRAKEN2_PATH="${KRAKEN2_PATH:-$HOME/software/kraken2-2.1.6/kraken2v2.1.6/k2}"
USE_DAEMON="${USE_DAEMON:-1}"
KRAKEN_CONFIDENCE="${KRAKEN_CONFIDENCE:-0.2}"
MIN_HIT_GROUPS="${MIN_HIT_GROUPS:-3}"
KEEP_KRAKEN_OUT="${KEEP_KRAKEN_OUT:-0}"

DEDUP="${DEDUP:-clumpify}"
DEDUP_MODE="${DEDUP_MODE:-all}"
DUPEDIST="${DUPEDIST:-50}"
CLUMPIFY_SUBS="${CLUMPIFY_SUBS:-0}"
CLUMPIFY_MEM="${CLUMPIFY_MEM:-60g}"

MIN_LEN="${MIN_LEN:-50}"
RPM_DENOM="${RPM_DENOM:-clean}"

MIN_DISTINCT_MINIMIZERS="${MIN_DISTINCT_MINIMIZERS:-1000}"
MIN_CLADE_READS="${MIN_CLADE_READS:-10}"
SUMMARY_RANK="${SUMMARY_RANK:-S}"

MEGAHIT_MIN_CONTIG_LEN="${MEGAHIT_MIN_CONTIG_LEN:-500}"
MEGAHIT_MIN_COUNT="${MEGAHIT_MIN_COUNT:-2}"
MEGAHIT_MEM="${MEGAHIT_MEM:-0.9}"
MEGAHIT_PRESET="${MEGAHIT_PRESET:-}"

DIAMOND_DB="${DIAMOND_DB:-/mnt/DISK4/clusteredNR_db/diamond_cluster_nr.dmnd}"
DIAMOND_MODE="${DIAMOND_MODE:-default}"
DIAMOND_MIN_ID="${DIAMOND_MIN_ID:-70}"
DIAMOND_MAX_TARGETS="${DIAMOND_MAX_TARGETS:-5}"
DIAMOND_EVALUE="${DIAMOND_EVALUE:-1e-25}"
DIAMOND_BLOCK="${DIAMOND_BLOCK:--b20.0}"

HOST_TAXON="${HOST_TAXON:-Arthropoda}"
MIN_NONHOST_LEN="${MIN_NONHOST_LEN:-1000}"
KEEP_BAM="${KEEP_BAM:-1}"

CLUMPIFY_ENV="${CLUMPIFY_ENV:-}"
FASTP_ENV="${FASTP_ENV:-}"
SEQKIT_ENV="${SEQKIT_ENV:-}"
MEGAHIT_ENV="${MEGAHIT_ENV:-}"
MINIMAP_ENV="${MINIMAP_ENV:-samtools_new}"
DIAMOND_ENV="${DIAMOND_ENV:-diamond_env}"

# fastp saturates around 16 threads and warns above it
FASTP_THREADS=$(( THREADS > 16 ? 16 : THREADS ))

REPORT_DIR="$OUTPUT_DIR/kraken2_reports"
FILTERED_DIR="$OUTPUT_DIR/filtered_hits"
QC_DIR="$OUTPUT_DIR/qc"
BLOB_DIR="$OUTPUT_DIR/blobtables"
mkdir -p "$REPORT_DIR" "$FILTERED_DIR" "$QC_DIR" "$BLOB_DIR"
FAILED_LOG="$OUTPUT_DIR/failed_samples.log"

RUN_P1=0; RUN_P2=0
IFS=',' read -ra PHASE_LIST <<< "$PHASE"
for P in "${PHASE_LIST[@]}"; do
    case "$P" in
        1)       RUN_P1=1 ;;
        2)       RUN_P2=1 ;;
        all)     RUN_P1=1; RUN_P2=1 ;;
        *)       echo "❌ unknown phase: $P (use 1, 2, all, or a comma list)"
                 exit 1 ;;
    esac
done

# ===========================
# Helpers
# ===========================
format_duration() {
    local seconds=$1
    printf "%02d:%02d:%02d" $((seconds/3600)) $(((seconds%3600)/60)) $((seconds%60))
}

log_fail() {
    echo "$(date '+%Y-%m-%d %H:%M:%S') - $1 failed in phase $2" >> "$FAILED_LOG"
}

# conda activate trips `set -u` on some conda versions
conda_on() {
    [[ -z "$1" ]] && return 0
    set +u
    if ! conda activate "$1" 2>/dev/null; then
        set -u
        echo "  ❌ could not activate conda env '$1'" >&2
        echo "     check the name with: conda env list" >&2
        echo "     if conda is not a shell function here, add this to your wrapper:" >&2
        echo "       source \"\$(conda info --base)/etc/profile.d/conda.sh\"" >&2
        return 1
    fi
    set -u
}
conda_off() {
    [[ -z "$1" ]] && return 0
    set +u; conda deactivate; set -u
}

# count_reads <fastq.gz> <cache_file>  -> echoes read count, caches it
count_reads() {
    local FQ="$1" CACHE="$2"
    if [[ -s "$CACHE" ]]; then
        cat "$CACHE"
        return 0
    fi
    local N
    N=$(seqkit stats -j 8 -T "$FQ" | awk 'NR==2 {print $4}')
    echo "$N" > "$CACHE"
    echo "$N"
}

cleanup() {
    if [[ "$USE_DAEMON" == "1" && "$RUN_P1" == "1" ]]; then
        "$KRAKEN2_PATH" clean --stop-daemon >/dev/null 2>&1 || true
    fi
}
trap cleanup EXIT

# ===========================
# Preflight
# ===========================
MISSING=()
WARNINGS=()
need() { command -v "$1" >/dev/null 2>&1 || MISSING+=("$1"); }

# need_in <conda_env> <command> — check a tool inside its env when one is set.
# A tool with NO env configured must be on PATH: that is a hard failure.
# A tool WITH an env configured is only warned about, because the env gets
# activated at runtime anyway and preflight cannot always see into it from a
# non-interactive shell. Set DEBUG_PREFLIGHT=1 to see why activation failed.
need_in() {
    local ENV_NAME="$1" CMD="$2" BASE ENVDIR
    if [[ -z "$ENV_NAME" ]]; then
        command -v "$CMD" >/dev/null 2>&1 || MISSING+=("$CMD (not on PATH)")
        return
    fi

    if ( set +u; conda activate "$ENV_NAME" >/dev/null 2>&1 &&
         command -v "$CMD" >/dev/null 2>&1 ); then
        return
    fi

    # fallback: env given as a path, or as a name under the conda base
    BASE=$(conda info --base 2>/dev/null || true)
    for ENVDIR in "$ENV_NAME" ${BASE:+"$BASE/envs/$ENV_NAME"}; do
        if [[ -n "$ENVDIR" && -x "$ENVDIR/bin/$CMD" ]]; then
            return
        fi
    done

    WARNINGS+=("could not confirm '$CMD' in conda env '$ENV_NAME' — will try activating it at runtime")
    if [[ "${DEBUG_PREFLIGHT:-0}" == "1" ]]; then
        echo "   [debug] activating '$ENV_NAME' for $CMD reported:" >&2
        ( set +u; conda activate "$ENV_NAME" ) 2>&1 | sed 's/^/   [debug] /' >&2
    fi
}

need python3
need gawk
if [[ "$RUN_P1" == "1" ]]; then
    need_in "$FASTP_ENV"  fastp
    need_in "$SEQKIT_ENV" seqkit
    [[ "$DEDUP" == "clumpify" ]] && need_in "$CLUMPIFY_ENV" clumpify.sh
    [[ -x "$KRAKEN2_PATH" ]] || MISSING+=("$KRAKEN2_PATH")
    [[ -d "$KRAKEN_DB" ]]    || MISSING+=("kraken2 db: $KRAKEN_DB")
fi
if [[ "$RUN_P2" == "1" ]]; then
    need_in "$MEGAHIT_ENV" megahit
    need_in "$MINIMAP_ENV" minimap2
    need_in "$MINIMAP_ENV" samtools
    need_in "$DIAMOND_ENV" diamond
    [[ -f "$DIAMOND_DB" ]] || MISSING+=("diamond db: $DIAMOND_DB")
fi

if (( ${#MISSING[@]} > 0 )) && [[ "${SKIP_PREFLIGHT:-0}" != "1" ]]; then
    echo "❌ Missing prerequisites:"
    printf '%s\n' "${MISSING[@]}" | sort -u | sed 's/^/   - /'
    echo "   (tools inside a conda env? set CLUMPIFY_ENV / MEGAHIT_ENV / etc.)"
    echo "   (override with SKIP_PREFLIGHT=1 if you know these resolve at runtime)"
    exit 1
fi

if (( ${#WARNINGS[@]} > 0 )); then
    printf '%s\n' "${WARNINGS[@]}" | sort -u | sed 's/^/⚠️  /'
    echo "   Run with DEBUG_PREFLIGHT=1 to see the underlying conda error."
    echo
fi

case "$RPM_DENOM" in
    raw|dedup|clean) ;;
    *) echo "❌ RPM_DENOM must be raw, dedup, or clean"; exit 1 ;;
esac

# --- DIAMOND: keep the search on close homologs only ---
if [[ -n "${DIAMOND_SENSITIVITY:-}" ]]; then
    echo "❌ DIAMOND_SENSITIVITY was removed. Use DIAMOND_MODE=fast|default|mid-sensitive."
    exit 1
fi
case "$DIAMOND_MODE" in
    ""|default)          DIAMOND_MODE_ARGS=() ;;
    fast|mid-sensitive)  DIAMOND_MODE_ARGS=(--"$DIAMOND_MODE") ;;
    sensitive|more-sensitive|very-sensitive|ultra-sensitive)
        echo "❌ DIAMOND_MODE=$DIAMOND_MODE is for divergent homolog discovery."
        echo "   This pipeline targets known organisms: use fast, default, or mid-sensitive."
        exit 1 ;;
    *)  echo "❌ DIAMOND_MODE must be fast, default, or mid-sensitive"; exit 1 ;;
esac
if ! [[ "$DIAMOND_MIN_ID" =~ ^[0-9]+([.][0-9]+)?$ ]] ||
   gawk -v x="$DIAMOND_MIN_ID" 'BEGIN{ exit !(x > 100) }'; then
    echo "❌ DIAMOND_MIN_ID must be a number from 0 to 100"; exit 1
fi
if [[ "$RUN_P2" == "1" ]] && gawk -v x="$DIAMOND_MIN_ID" 'BEGIN{ exit !(x < 50) }'; then
    echo "⚠️  DIAMOND_MIN_ID=$DIAMOND_MIN_ID is low for a known-organism search;"
    echo "    distant homologs will be reported and can mis-assign contigs."
    echo
fi

echo "===== DNA metagenomics ====="
echo "  samples     : $CSV_FILE"
echo "  output      : $OUTPUT_DIR"
echo "  phase       : $PHASE"
[[ "$RUN_P1" == "1" ]] && echo "  dedup       : $DEDUP ($DEDUP_MODE, subs=$CLUMPIFY_SUBS)"
[[ "$RUN_P1" == "1" ]] && echo "  RPM denom   : $RPM_DENOM reads"
[[ "$RUN_P2" == "1" ]] && echo "  assembly    : megahit (min-count=$MEGAHIT_MIN_COUNT, min-len=$MEGAHIT_MIN_CONTIG_LEN)"
[[ "$RUN_P2" == "1" ]] && echo "  diamond     : mode=${DIAMOND_MODE:-default}, id>=${DIAMOND_MIN_ID}%, evalue<=${DIAMOND_EVALUE}"
echo

# ===============================================================
# PHASE 1: dedup -> fastp -> Kraken2Uniq
# ===============================================================
if [[ "$RUN_P1" == "1" ]]; then
echo "===== Phase 1: QC + Kraken2Uniq ====="

while IFS=, read -r -u 3 SAMPLE READ1 READ2 REST || [[ -n "${SAMPLE:-}" ]]; do

    SAMPLE="${SAMPLE//[$'\t\r\n ']/}"
    if [[ -z "$SAMPLE" || "$SAMPLE" == \#* ]]; then continue; fi
    READ1="${READ1//[$'\t\r\n']/}"
    READ2="${READ2//[$'\t\r\n']/}"

    (
        echo "🔬 $SAMPLE"
        SAMPLE_DIR="$OUTPUT_DIR/$SAMPLE"
        DEDUP_DIR="$SAMPLE_DIR/dedup"
        FASTP_DIR="$SAMPLE_DIR/fastp"
        KRAKEN_DIR="$SAMPLE_DIR/kraken2"
        LOG_DIR="$SAMPLE_DIR/logs"
        mkdir -p "$DEDUP_DIR" "$FASTP_DIR" "$KRAKEN_DIR" "$LOG_DIR"

        [[ -s "$READ1" ]] || { echo "  ❌ missing R1: $READ1"; exit 1; }
        [[ -s "$READ2" ]] || { echo "  ❌ missing R2: $READ2"; exit 1; }

        # --- Step 1: deduplication ---
        DD_R1="$DEDUP_DIR/${SAMPLE}_dedup_R1.fastq.gz"
        DD_R2="$DEDUP_DIR/${SAMPLE}_dedup_R2.fastq.gz"
        DD_LOG="$LOG_DIR/${SAMPLE}_clumpify.log"
        DD_DONE="$LOG_DIR/${SAMPLE}_dedup.done"

        if [[ "$DEDUP" == "clumpify" ]]; then
            if [[ -f "$DD_DONE" ]]; then
                echo "  ✅ Skipping clumpify (done)"
            else
                echo "  🧬 Running clumpify (dedupe=$DEDUP_MODE)..."
                START=$(date +%s)
                OPTICAL_ARGS="optical=f"
                [[ "$DEDUP_MODE" == "optical" ]] && OPTICAL_ARGS="optical=t dupedist=$DUPEDIST"
                conda_on "$CLUMPIFY_ENV"
                clumpify.sh -Xmx"$CLUMPIFY_MEM" \
                    in1="$READ1" in2="$READ2" \
                    out1="$DD_R1" out2="$DD_R2" \
                    dedupe=t subs="$CLUMPIFY_SUBS" $OPTICAL_ARGS \
                    threads="$THREADS" > "$DD_LOG" 2>&1
                conda_off "$CLUMPIFY_ENV"
                END=$(date +%s)
                echo "  🕒 clumpify completed in $(format_duration $((END - START)))"
                touch "$DD_DONE"
            fi
            IN_R1="$DD_R1"; IN_R2="$DD_R2"
        else
            IN_R1="$READ1"; IN_R2="$READ2"
        fi

        # --- Step 2: fastp ---
        FP_R1="$FASTP_DIR/${SAMPLE}_clean_R1.fastq.gz"
        FP_R2="$FASTP_DIR/${SAMPLE}_clean_R2.fastq.gz"
        FP_LOG="$LOG_DIR/${SAMPLE}_fastp.log"
        FP_DONE="$LOG_DIR/${SAMPLE}_fastp.done"

        FASTP_DEDUP_ARGS=()
        [[ "$DEDUP" == "fastp" ]] && FASTP_DEDUP_ARGS=(--dedup --dup_calc_accuracy 3)

        if [[ -f "$FP_DONE" ]]; then
            echo "  ✅ Skipping fastp (done)"
        else
            echo "  🧼 Running fastp..."
            START=$(date +%s)
            conda_on "$FASTP_ENV"
            fastp -i "$IN_R1" -I "$IN_R2" -o "$FP_R1" -O "$FP_R2" \
                  -q 20 -l "$MIN_LEN" --thread "$FASTP_THREADS" \
                  "${FASTP_DEDUP_ARGS[@]}" \
                  --html "$FASTP_DIR/${SAMPLE}_fastp.html" \
                  --json "$FASTP_DIR/${SAMPLE}_fastp.json" \
                  > "$FP_LOG" 2>&1 < /dev/null
            conda_off "$FASTP_ENV"
            END=$(date +%s)
            echo "  🕒 fastp completed in $(format_duration $((END - START)))"
            touch "$FP_DONE"
        fi

        # --- Step 3: read accounting ---
        conda_on "$SEQKIT_ENV"
        RAW_READS=$(count_reads "$READ1" "$LOG_DIR/${SAMPLE}_raw.count")
        if [[ "$DEDUP" == "clumpify" ]]; then
            DEDUP_READS=$(count_reads "$DD_R1" "$LOG_DIR/${SAMPLE}_dedup.count")
        else
            DEDUP_READS="$RAW_READS"
        fi
        CLEAN_READS=$(count_reads "$FP_R1" "$LOG_DIR/${SAMPLE}_clean.count")
        conda_off "$SEQKIT_ENV"

        DUP_RATE=$(gawk -v r="$RAW_READS" -v d="$DEDUP_READS" \
            'BEGIN{ printf("%.4f", (r>0) ? (1 - d/r) : 0) }')

        case "$RPM_DENOM" in
            raw)   DENOM="$RAW_READS" ;;
            dedup) DENOM="$DEDUP_READS" ;;
            clean) DENOM="$CLEAN_READS" ;;
        esac

        printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
            "$SAMPLE" "$RAW_READS" "$DEDUP_READS" "$CLEAN_READS" "$DUP_RATE" "$DENOM" \
            > "$QC_DIR/${SAMPLE}.qc.tsv"
        echo "  📊 raw=$RAW_READS dedup=$DEDUP_READS clean=$CLEAN_READS dup_rate=$DUP_RATE"

        # --- Step 4: Kraken2Uniq ---
        KRKN_RPT="$KRAKEN_DIR/${SAMPLE}_kraken.report"
        KRKN_DONE="$LOG_DIR/${SAMPLE}_kraken2.done"

        if [[ -f "$KRKN_DONE" ]]; then
            echo "  ✅ Skipping Kraken2 (done)"
        else
            echo "  🧫 Running Kraken2Uniq..."
            START=$(date +%s)
            KRKN_ARGS=(classify --paired "$FP_R1" "$FP_R2"
                       --threads "$THREADS" --db "$KRAKEN_DB"
                       --report "$KRKN_RPT" --report-minimizer-data
                       --confidence "$KRAKEN_CONFIDENCE"
                       --minimum-hit-groups "$MIN_HIT_GROUPS")
            [[ "$USE_DAEMON" == "1" ]] && KRKN_ARGS+=(--use-daemon)
            if [[ "$KEEP_KRAKEN_OUT" == "1" ]]; then
                KRKN_ARGS+=(--output "$KRAKEN_DIR/${SAMPLE}_kraken.out")
            else
                KRKN_ARGS+=(--output /dev/null)
            fi
            "$KRAKEN2_PATH" "${KRKN_ARGS[@]}" > /dev/null 2> "$LOG_DIR/${SAMPLE}_kraken2.log"
            END=$(date +%s)
            echo "  🕒 Kraken2 completed in $(format_duration $((END - START)))"
            touch "$KRKN_DONE"
        fi

        # --- Step 5: RPM report + filtered hits ---
        # Report columns with --report-minimizer-data (tab-delimited):
        #   1 pct  2 clade_frags  3 direct_frags  4 distinct_minimizers
        #   5 total_minimizers  6 rank  7 taxid  8 name (space-indented)
        FINAL_REPORT="$REPORT_DIR/${SAMPLE}.rpm.report"
        FILTERED="$FILTERED_DIR/${SAMPLE}.filtered.tsv"

        gawk -F'\t' -v OFS='\t' -v total="$DENOM" '
            BEGIN {
                print "rpm","pct","clade_frags","direct_frags",
                      "distinct_minimizers","total_minimizers","duplicity",
                      "rank","taxid","name","depth"
            }
            {
                name = $8; depth = 0
                while (substr(name, 1, 2) == "  ") { name = substr(name, 3); depth++ }
                rpm = (total > 0) ? ($2 / total * 1e6) : 0
                dup = ($4 > 0) ? ($5 / $4) : 0
                printf("%.4f\t%s\t%s\t%s\t%s\t%s\t%.3f\t%s\t%s\t%s\t%d\n",
                       rpm, $1, $2, $3, $4, $5, dup, $6, $7, name, depth)
            }' "$KRKN_RPT" > "$FINAL_REPORT"

        gawk -F'\t' -v OFS='\t' \
             -v rank="$SUMMARY_RANK" \
             -v minmin="$MIN_DISTINCT_MINIMIZERS" \
             -v minreads="$MIN_CLADE_READS" '
            NR == 1 { print; next }
            $8 == rank && $5 + 0 >= minmin && $3 + 0 >= minreads { print }
        ' "$FINAL_REPORT" > "$FILTERED"

        echo "  🎯 $(( $(wc -l < "$FILTERED") - 1 )) hits at rank $SUMMARY_RANK passing filters"
    ) || { echo "❌ $SAMPLE failed in phase 1"; log_fail "$SAMPLE" "1"; }

done 3< <(tail -n +2 "$CSV_FILE" | tr -d '\r')
fi

# ===============================================================
# PHASE 2: MEGAHIT -> coverage -> DIAMOND -> blob table
# ===============================================================
if [[ "$RUN_P2" == "1" ]]; then
echo
echo "===== Phase 2: assembly + coverage + taxonomy ====="

while IFS=, read -r -u 3 SAMPLE READ1 READ2 REST || [[ -n "${SAMPLE:-}" ]]; do

    SAMPLE="${SAMPLE//[$'\t\r\n ']/}"
    if [[ -z "$SAMPLE" || "$SAMPLE" == \#* ]]; then continue; fi

    (
        echo "🔬 $SAMPLE"
        SAMPLE_DIR="$OUTPUT_DIR/$SAMPLE"
        FASTP_DIR="$SAMPLE_DIR/fastp"
        ASM_DIR="$SAMPLE_DIR/megahit"
        MAP_DIR="$SAMPLE_DIR/mapping"
        TAX_DIR="$SAMPLE_DIR/taxonomy"
        LOG_DIR="$SAMPLE_DIR/logs"
        mkdir -p "$MAP_DIR" "$TAX_DIR" "$LOG_DIR"

        FP_R1="$FASTP_DIR/${SAMPLE}_clean_R1.fastq.gz"
        FP_R2="$FASTP_DIR/${SAMPLE}_clean_R2.fastq.gz"
        [[ -s "$FP_R1" && -s "$FP_R2" ]] || {
            echo "  ❌ phase 1 reads not found — run phase 1 first"; exit 1; }

        CONTIGS="$ASM_DIR/final.contigs.fa"

        # --- Step 1: MEGAHIT ---
        ASM_DONE="$LOG_DIR/${SAMPLE}_megahit.done"
        if [[ -f "$ASM_DONE" ]]; then
            echo "  ✅ Skipping MEGAHIT (done)"
        else
            START=$(date +%s)
            conda_on "$MEGAHIT_ENV"
            MEGAHIT_ARGS=(-t "$THREADS" -m "$MEGAHIT_MEM"
                          --min-contig-len "$MEGAHIT_MIN_CONTIG_LEN"
                          --min-count "$MEGAHIT_MIN_COUNT")
            [[ -n "$MEGAHIT_PRESET" ]] && MEGAHIT_ARGS+=(--presets "$MEGAHIT_PRESET")

            if [[ -f "$ASM_DIR/options.json" ]]; then
                echo "  ♻️  Resuming interrupted MEGAHIT run..."
                megahit --continue -o "$ASM_DIR" < /dev/null
            else
                echo "  🛠️  Running MEGAHIT..."
                rm -rf "$ASM_DIR"
                megahit -1 "$FP_R1" -2 "$FP_R2" -o "$ASM_DIR" \
                        "${MEGAHIT_ARGS[@]}" < /dev/null
            fi
            conda_off "$MEGAHIT_ENV"
            END=$(date +%s)
            [[ -s "$CONTIGS" ]] || { echo "  ❌ no contigs produced"; exit 1; }
            echo "  🕒 MEGAHIT completed in $(format_duration $((END - START)))"
            touch "$ASM_DONE"
        fi

        echo "  📦 $(grep -c '^>' "$CONTIGS") contigs >= ${MEGAHIT_MIN_CONTIG_LEN} nt"

        # --- Step 2: map reads back for coverage ---
        BAM="$MAP_DIR/${SAMPLE}.sorted.bam"
        COV_TSV="$MAP_DIR/${SAMPLE}.coverage.tsv"
        MAP_DONE="$LOG_DIR/${SAMPLE}_coverage.done"

        if [[ -f "$MAP_DONE" ]]; then
            echo "  ✅ Skipping coverage (done)"
        else
            echo "  🗺️  Mapping reads back (minimap2 -ax sr)..."
            START=$(date +%s)
            conda_on "$MINIMAP_ENV"
            SORT_THREADS=$(( THREADS > 8 ? 8 : THREADS ))
            minimap2 -ax sr -t "$THREADS" "$CONTIGS" "$FP_R1" "$FP_R2" \
                2> "$LOG_DIR/${SAMPLE}_minimap2.log" \
              | samtools view -@ 4 -bh -F 0x900 - \
              | samtools sort -@ "$SORT_THREADS" -o "$BAM" -
            samtools index -@ "$SORT_THREADS" "$BAM"
            samtools coverage "$BAM" > "$COV_TSV"
            conda_off "$MINIMAP_ENV"
            END=$(date +%s)
            echo "  🕒 Coverage completed in $(format_duration $((END - START)))"
            touch "$MAP_DONE"
        fi

        # --- Step 3: DIAMOND blastx for contig taxonomy ---
        # Close-homolog search: identity floor applied at search time, and
        # the sensitive modes are blocked in preflight.
        HITS="$TAX_DIR/${SAMPLE}_diamond_hits.tsv"
        DMND_DONE="$LOG_DIR/${SAMPLE}_diamond.done"

        if [[ -f "$DMND_DONE" ]]; then
            echo "  ✅ Skipping DIAMOND (done)"
        else
            echo "  💎 Running DIAMOND blastx (mode=${DIAMOND_MODE:-default}, id>=${DIAMOND_MIN_ID}%)..."
            START=$(date +%s)
            conda_on "$DIAMOND_ENV"
            diamond blastx -d "$DIAMOND_DB" -q "$CONTIGS" -o "$HITS" \
                --outfmt 6 qseqid sseqid staxids bitscore evalue pident length \
                           skingdoms sphylums sscinames \
                "${DIAMOND_MODE_ARGS[@]}" \
                --id "$DIAMOND_MIN_ID" \
                --max-target-seqs "$DIAMOND_MAX_TARGETS" \
                --evalue "$DIAMOND_EVALUE" \
                --threads "$THREADS" \
                $DIAMOND_BLOCK \
                2> "$LOG_DIR/${SAMPLE}_diamond.log" < /dev/null
            conda_off "$DIAMOND_ENV"
            END=$(date +%s)
            echo "  🕒 DIAMOND completed in $(format_duration $((END - START)))"
            touch "$DMND_DONE"
        fi

        # --- Step 4: blob table + host split ---
        echo "  🧩 Building blob table..."
        python3 - "$CONTIGS" "$COV_TSV" "$HITS" "$TAX_DIR/$SAMPLE" \
                  "$HOST_TAXON" "$MIN_NONHOST_LEN" <<'PYEOF'
import os
import sys

(contigs_fa, cov_tsv, hits_tsv, out_prefix, host_re,
 min_nonhost_len) = sys.argv[1:7]
min_nonhost_len = int(min_nonhost_len)
host_pat = host_re.lower()


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
    if name:
        yield name, "".join(seq)


# contig length + GC
stats, seqs = {}, {}
for name, seq in read_fasta(contigs_fa):
    s = seq.upper()
    gc = s.count("G") + s.count("C")
    at = s.count("A") + s.count("T")
    stats[name] = (len(s), (gc / (gc + at)) if (gc + at) else 0.0)
    seqs[name] = seq

# coverage from samtools coverage
cov = {}
if os.path.exists(cov_tsv):
    with open(cov_tsv) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            cov[f[0]] = (f[3], f[5], f[6])  # numreads, breadth%, meandepth

# best DIAMOND hit per contig by bitscore
best = {}
if os.path.exists(hits_tsv):
    with open(hits_tsv) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            try:
                bits = float(f[3])
            except ValueError:
                continue
            if f[0] not in best or bits > best[f[0]][0]:
                best[f[0]] = (bits, f)

header = ["contig", "length", "gc", "meandepth", "breadth", "numreads",
          "taxid", "kingdom", "phylum", "sciname", "bitscore", "evalue", "pident"]

with open(out_prefix + ".blobtable.tsv", "w") as out:
    out.write("\t".join(header) + "\n")
    for name in sorted(stats, key=lambda n: -stats[n][0]):
        length, gc = stats[name]
        numreads, breadth, meandepth = cov.get(name, ("0", "0.00", "0.00"))
        if name in best:
            f = best[name][1]
            tax = [f[2], f[7] or "no-rank", f[8] or "no-rank", f[9] or "no-rank",
                   f[3], f[4], f[5]]
        else:
            tax = ["NA", "no-hit", "no-hit", "no-hit", "NA", "NA", "NA"]
        out.write("\t".join([name, str(length), f"{gc:.4f}",
                             meandepth, breadth, numreads] + tax) + "\n")

# per-phylum summary
summary = {}
for name in stats:
    length, _ = stats[name]
    phylum = (best[name][1][8] if name in best else "no-hit") or "no-rank"
    _, _, meandepth = cov.get(name, ("0", "0.00", "0.00"))
    try:
        depth = float(meandepth)
    except ValueError:
        depth = 0.0
    n, bp, wd = summary.get(phylum, (0, 0, 0.0))
    summary[phylum] = (n + 1, bp + length, wd + depth * length)

with open(out_prefix + ".phylum_summary.tsv", "w") as out:
    out.write("phylum\tcontigs\ttotal_bp\tpct_bp\twtd_mean_depth\n")
    total_bp = sum(v[1] for v in summary.values()) or 1
    for phylum, (n, bp, wd) in sorted(summary.items(), key=lambda kv: -kv[1][1]):
        out.write(f"{phylum}\t{n}\t{bp}\t{100.0 * bp / total_bp:.2f}"
                  f"\t{wd / bp if bp else 0:.2f}\n")

# split non-host and no-hit contigs
n_nonhost = n_nohit = 0
with open(out_prefix + "_nonhost.fasta", "w") as nh, \
     open(out_prefix + "_nohit.fasta", "w") as nohit:
    for name in stats:
        length, _ = stats[name]
        if length < min_nonhost_len:
            continue
        hit = best[name][1] if name in best else None
        if hit is None:
            nohit.write(f">{name}\n{seqs[name]}\n")
            n_nohit += 1
            continue
        phylum = (hit[8] or "").lower()
        kingdom = (hit[7] or "").lower()
        if host_pat and (host_pat in phylum or host_pat in kingdom):
            continue
        nh.write(f">{name}\n{seqs[name]}\n")
        n_nonhost += 1

print(f"     {len(stats)} contigs | {n_nonhost} non-host | {n_nohit} no-hit")
PYEOF

        cp "$TAX_DIR/${SAMPLE}.blobtable.tsv"      "$BLOB_DIR/" 2>/dev/null || true
        cp "$TAX_DIR/${SAMPLE}.phylum_summary.tsv" "$BLOB_DIR/" 2>/dev/null || true

        if [[ "$KEEP_BAM" == "0" ]]; then
            rm -f "$BAM" "$BAM.bai"
        fi
    ) || { echo "❌ $SAMPLE failed in phase 2"; log_fail "$SAMPLE" "2"; }

done 3< <(tail -n +2 "$CSV_FILE" | tr -d '\r')
fi

# ===============================================================
# Cross-sample summaries
# ===============================================================
echo
echo "===== Building cross-sample summaries ====="

if compgen -G "$QC_DIR/*.qc.tsv" > /dev/null; then
    {
        printf "sample\traw_reads\tdedup_reads\tclean_reads\tdup_rate\trpm_denominator\n"
        cat "$QC_DIR"/*.qc.tsv | sort
    } > "$OUTPUT_DIR/qc_summary.tsv"
fi

if compgen -G "$BLOB_DIR/*.phylum_summary.tsv" > /dev/null; then
    {
        printf "sample\tphylum\tcontigs\ttotal_bp\tpct_bp\twtd_mean_depth\n"
        for F in "$BLOB_DIR"/*.phylum_summary.tsv; do
            S=$(basename "$F" .phylum_summary.tsv)
            tail -n +2 "$F" | sed "s/^/${S}\t/"
        done
    } > "$OUTPUT_DIR/phylum_summary_all.tsv"
fi

python3 - "$REPORT_DIR" "$OUTPUT_DIR" "$SUMMARY_RANK" \
         "$MIN_DISTINCT_MINIMIZERS" "$MIN_CLADE_READS" <<'PYEOF'
import csv, glob, os, sys

report_dir, out_dir, rank, min_min, min_reads = sys.argv[1:6]
min_min, min_reads = int(min_min), int(min_reads)

reports = sorted(glob.glob(os.path.join(report_dir, "*.rpm.report")))
if not reports:
    sys.exit(0)

samples, rpm, minim, names = [], {}, {}, {}

for path in reports:
    sample = os.path.basename(path).replace(".rpm.report", "")
    samples.append(sample)
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["rank"] != rank:
                continue
            if int(row["distinct_minimizers"]) < min_min:
                continue
            if int(row["clade_frags"]) < min_reads:
                continue
            taxid = row["taxid"]
            names[taxid] = row["name"]
            rpm.setdefault(taxid, {})[sample] = float(row["rpm"])
            minim.setdefault(taxid, {})[sample] = int(row["distinct_minimizers"])

def write_matrix(table, filename, fmt):
    order = sorted(table, key=lambda t: -sum(table[t].values()))
    with open(os.path.join(out_dir, filename), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["taxid", "name"] + samples)
        for taxid in order:
            w.writerow([taxid, names[taxid]] +
                       [fmt(table[taxid].get(s, 0)) for s in samples])

write_matrix(rpm,   "rpm_matrix.tsv",       lambda v: f"{v:.4f}")
write_matrix(minim, "minimizer_matrix.tsv", lambda v: str(v))
print(f"  📈 {len(rpm)} taxa x {len(samples)} samples written to rpm_matrix.tsv")
PYEOF

echo
echo "✅ Pipeline complete."
echo "   Kraken2 reports  : $REPORT_DIR"
echo "   Filtered hits    : $FILTERED_DIR"
echo "   Blob tables      : $BLOB_DIR"
echo "   Contigs / fastas : $OUTPUT_DIR/<sample>/{megahit,taxonomy}"
[[ -s "$FAILED_LOG" ]] && echo "   ⚠️  Failures logged in: $FAILED_LOG"
exit 0