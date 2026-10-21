#!/bin/bash
# ===============================================================
#
#   minimap2 -> extract mapped PAIRS -> SPAdes
#
# Sample sheet (CSV, with header row):
#   sample,read1,read2[,anything_else]
#   Point read1/read2 at whichever reads you want recruited — raw, or the
#   cleaned reads from a previous pipeline run.
# ===============================================================

# >>> Conda initialize >>>
eval "$(conda shell.bash hook)"

set -euo pipefail

if [[ $# -lt 3 ]]; then
    cat <<'USAGE'
Usage: bait_assemble.sh <reference> <samples.csv> <output_dir>

  <reference>   Either a single FASTA of target genomes, OR a directory of
                .fa/.fasta/.fna (optionally .gz) files. A directory is
                concatenated into one reference with sequence IDs prefixed
                by filename, so IDs cannot collide across genomes.

Environment overrides:
  THREADS=56
  MM2_PRESET=sr              minimap2 preset. 'sr' for short reads.
  MM2_INDEX_BATCH=           minimap2 -I. Defaults to reference size + 4G.
                             MUST exceed the reference, or minimap2 splits
                             the index into batches and each batch emits its
                             own primary alignment, breaking competitive
                             assignment across genomes.
  MIN_ALN_ID=0               drop alignments below this identity fraction
                             (0 = off). Useful when conserved regions such
                             as rRNA operons recruit unrelated reads.
                             Uses samtools --expr where available.
  MIN_MAPQ=0                 samtools -q. Leave at 0 when the collection
                             contains related genomes: shared sequence drives
                             MAPQ to zero and filtering discards real signal.

  ASSEMBLE=1                 0 = map and extract reads only, no assembly
  SPADES_PATH=$HOME/software/SPAdes-4.2.0-Linux/bin/spades.py
  SPADES_MODE=               empty (default) = plain SPAdes: the general
                             multi-cell pipeline, conservative graph
                             simplification, BayesHammer error correction on.
                             Other values: --isolate (faster/cleaner on high,
                             even coverage, but forbids --careful), --meta
                             (uneven community coverage, no --careful, no
                             --cov-cutoff), --careful (plain + MismatchCorrector,
                             lowest mismatch/indel rate - use when a percent
                             identity call depends on it). --careful and
                             --isolate are mutually exclusive.
  SPADES_MEM=250             SPAdes -m, in GB
  MIN_CONTIG_LEN=300         SPAdes has no length flag; contigs are filtered
                             with seqkit afterwards
  KEEP_BAM=1                 0 = delete the BAM after reads are extracted

  MINIMAP_ENV= / SEQKIT_ENV= / SPADES_ENV=
                             conda envs. minimap2 and samtools share a pipe,
                             so MINIMAP_ENV must contain BOTH.
USAGE
    exit 1
fi

REF_INPUT="$1"
CSV_FILE="$(realpath "$2")"
OUTPUT_DIR="$(realpath "$3")"

THREADS="${THREADS:-56}"
MM2_PRESET="${MM2_PRESET:-sr}"
MM2_INDEX_BATCH="${MM2_INDEX_BATCH:-}"
MIN_ALN_ID="${MIN_ALN_ID:-0}"
MIN_MAPQ="${MIN_MAPQ:-0}"

ASSEMBLE="${ASSEMBLE:-1}"
SPADES_PATH="${SPADES_PATH:-$HOME/software/SPAdes-4.2.0-Linux/bin/spades.py}"
SPADES_MODE="${SPADES_MODE:-}"
SPADES_MEM="${SPADES_MEM:-250}"
MIN_CONTIG_LEN="${MIN_CONTIG_LEN:-300}"
KEEP_BAM="${KEEP_BAM:-1}"

MINIMAP_ENV="${MINIMAP_ENV:-}"
SEQKIT_ENV="${SEQKIT_ENV:-}"
SPADES_ENV="${SPADES_ENV:-}"

REF_DIR="$OUTPUT_DIR/reference"
mkdir -p "$REF_DIR"
FAILED_LOG="$OUTPUT_DIR/failed_samples.log"

# Everything in the mapping pipe runs concurrently, so budget THREADS
# across it instead of asking each stage for all of them.
SORT_T=$(( THREADS > 8 ? 8 : THREADS ))
VIEW_T=4
MM2_T=$(( THREADS - SORT_T - VIEW_T ))
(( MM2_T < 1 )) && MM2_T=1

# ===========================
# Helpers
# ===========================
format_duration() {
    local s=$1
    printf "%02d:%02d:%02d" $((s/3600)) $(((s%3600)/60)) $((s%60))
}

conda_on() {
    [[ -z "$1" ]] && return 0
    set +u
    if ! conda activate "$1" 2>/dev/null; then
        set -u
        echo "  ❌ could not activate conda env '$1'" >&2
        echo "     if conda is not a shell function here, add to your wrapper:" >&2
        echo "       source \"\$(conda info --base)/etc/profile.d/conda.sh\"" >&2
        return 1
    fi
    set -u
}
conda_off() {
    [[ -z "$1" ]] && return 0
    set +u; conda deactivate; set -u
}

# ===========================
# Preflight
# ===========================
MISSING=(); WARNINGS=()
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
    BASE=$(conda info --base 2>/dev/null || true)
    for ENVDIR in "$ENV_NAME" ${BASE:+"$BASE/envs/$ENV_NAME"}; do
        [[ -n "$ENVDIR" && -x "$ENVDIR/bin/$CMD" ]] && return
    done
    WARNINGS+=("could not confirm '$CMD' in conda env '$ENV_NAME' — will try activating it at runtime")
}

command -v gawk >/dev/null 2>&1 || MISSING+=("gawk (not on PATH)")
need_in "$MINIMAP_ENV" minimap2
need_in "$MINIMAP_ENV" samtools
need_in "$SEQKIT_ENV"  seqkit
if [[ "$ASSEMBLE" == "1" ]]; then
    if [[ ! -x "$SPADES_PATH" ]]; then
        if [[ -n "$SPADES_ENV" ]]; then
            WARNINGS+=("SPAdes not executable at $SPADES_PATH — will try SPADES_ENV at runtime")
        else
            MISSING+=("spades.py not executable at: $SPADES_PATH")
        fi
    fi
fi
[[ -e "$CSV_FILE" ]] || MISSING+=("sample sheet: $CSV_FILE")
if [[ "$SPADES_MODE" == *--careful* && "$SPADES_MODE" == *--isolate* ]]; then
    MISSING+=("SPADES_MODE: --careful and --isolate are mutually exclusive")
fi

if (( ${#MISSING[@]} > 0 )) && [[ "${SKIP_PREFLIGHT:-0}" != "1" ]]; then
    echo "❌ Missing prerequisites:"
    printf '%s\n' "${MISSING[@]}" | sort -u | sed 's/^/   - /'
    echo "   (override with SKIP_PREFLIGHT=1 if these resolve at runtime)"
    exit 1
fi
if (( ${#WARNINGS[@]} > 0 )); then
    printf '%s\n' "${WARNINGS[@]}" | sort -u | sed 's/^/⚠️  /'
    echo
fi

# ===============================================================
# Build the reference
# ===============================================================
REF="$REF_DIR/target_genomes.fasta"
GENOME_MAP="$REF_DIR/genome_sources.tsv"

if [[ -d "$REF_INPUT" ]]; then
    if [[ -s "$REF" && -s "$GENOME_MAP" ]]; then
        echo "✅ Reusing built reference: $REF"
    else
        echo "🧱 Building reference from $(basename "$REF_INPUT")/ ..."
        : > "$REF"; : > "$GENOME_MAP"
        NGENOMES=0
        shopt -s nullglob
        for F in "$REF_INPUT"/*.fa "$REF_INPUT"/*.fasta "$REF_INPUT"/*.fna \
                 "$REF_INPUT"/*.fa.gz "$REF_INPUT"/*.fasta.gz "$REF_INPUT"/*.fna.gz; do
            STEM=$(basename "$F"); STEM="${STEM%.gz}"; STEM="${STEM%.*}"
            STEM="${STEM//[^A-Za-z0-9._-]/_}"
            if [[ "$F" == *.gz ]]; then CATCMD=(zcat); else CATCMD=(cat); fi
            "${CATCMD[@]}" "$F" | gawk -v s="$STEM" '
                /^>/ { sub(/^>/, ""); split($0, a, " "); print ">" s "|" a[1]; next }
                     { print }' >> "$REF"
            printf "%s\t%s\n" "$STEM" "$F" >> "$GENOME_MAP"
            NGENOMES=$((NGENOMES + 1))
        done
        shopt -u nullglob
        [[ "$NGENOMES" -gt 0 ]] || { echo "❌ no FASTA files found in $REF_INPUT"; exit 1; }
        echo "   $NGENOMES genomes, $(grep -c '^>' "$REF") sequences"
    fi
elif [[ -f "$REF_INPUT" ]]; then
    REF="$(realpath "$REF_INPUT")"
    echo "📄 Using reference file: $REF"
else
    echo "❌ reference not found: $REF_INPUT"; exit 1
fi

if [[ -z "$MM2_INDEX_BATCH" ]]; then
    REF_GB=$(( ( $(stat -c %s "$REF") / 1000000000 ) + 4 ))
    MM2_INDEX_BATCH="${REF_GB}G"
fi

echo "===== bait_assemble ====="
echo "  reference   : $REF"
echo "  samples     : $CSV_FILE"
echo "  output      : $OUTPUT_DIR"
echo "  mm2 preset  : $MM2_PRESET   (-I $MM2_INDEX_BATCH)"
if [[ "$ASSEMBLE" == "1" ]]; then
    echo "  assembler   : SPAdes ${SPADES_MODE:-(plain)} (-m ${SPADES_MEM}G, contigs >= ${MIN_CONTIG_LEN} nt)"
else
    echo "  assembler   : disabled (ASSEMBLE=0)"
fi
echo

# ===============================================================
# Per sample
# ===============================================================
while IFS=, read -r -u 3 SAMPLE READ1 READ2 REST || [[ -n "${SAMPLE:-}" ]]; do

    SAMPLE="${SAMPLE//[$'\t\r\n ']/}"
    if [[ -z "$SAMPLE" || "$SAMPLE" == \#* ]]; then continue; fi
    READ1="${READ1//[$'\t\r\n']/}"
    READ2="${READ2//[$'\t\r\n']/}"

    (
        echo "🔬 $SAMPLE"
        SDIR="$OUTPUT_DIR/$SAMPLE"
        LOG_DIR="$SDIR/logs"
        mkdir -p "$SDIR" "$LOG_DIR"

        [[ -s "$READ1" ]] || { echo "  ❌ missing R1: $READ1"; exit 1; }
        [[ -s "$READ2" ]] || { echo "  ❌ missing R2: $READ2"; exit 1; }

        BAM="$SDIR/${SAMPLE}.sorted.bam"
        MAP_DONE="$LOG_DIR/${SAMPLE}_map.done"

        # --- Step 1: map ---
        if [[ -f "$MAP_DONE" ]]; then
            echo "  ✅ Skipping mapping (done)"
        else
            conda_on "$MINIMAP_ENV"

            # Does this samtools support filter expressions (-e)?
            SAMVER=$(samtools --version 2>/dev/null | head -1 | gawk '{print $2}')
            HAVE_EXPR=0
            if [[ -n "$SAMVER" ]] && gawk -v v="$SAMVER" \
                 'BEGIN{ split(v, a, "."); exit !((a[1] > 1) || (a[1] == 1 && a[2] >= 16)) }'; then
                HAVE_EXPR=1
            fi

            FILTER_ARGS=()
            MAPQ_ARGS=()
            USE_AWK_FILTER=0

            # Never plain -q: it would discard an unmapped mate (MAPQ 0) and
            # break the pair that -G 12 preserves. Gate on MAPQ only for
            # records that actually mapped.
            if [[ "$MIN_MAPQ" != "0" ]]; then
                if [[ "$HAVE_EXPR" == "1" ]]; then
                    MAPQ_ARGS=(-e "flag.unmap || mapq >= $MIN_MAPQ")
                else
                    echo "  ⚠️  samtools $SAMVER cannot filter MAPQ without breaking"
                    echo "     pairs; ignoring MIN_MAPQ=$MIN_MAPQ for this run."
                fi
            fi

            if [[ "$MIN_ALN_ID" != "0" ]]; then
                if [[ "$HAVE_EXPR" == "1" ]]; then
                    MAXDIV=$(gawk -v m="$MIN_ALN_ID" 'BEGIN{ printf "%.4f", 1 - m }')
                    FILTER_ARGS=(-e "flag.unmap || [NM]/qlen <= $MAXDIV")
                else
                    USE_AWK_FILTER=1
                    echo "  ⚠️  samtools $SAMVER lacks --expr; falling back to a"
                    echo "     single-threaded awk filter, which bottlenecks at depth."
                fi
            fi

            echo "  🗺️  Mapping (minimap2 -t $MM2_T, sort -@ $SORT_T)..."
            START=$(date +%s)
            # -G 12 keeps a pair when EITHER mate mapped (excludes only records
            # with both 0x4 and 0x8 set); -F 0x900 drops secondary/supplementary.
            if [[ "$USE_AWK_FILTER" == "1" ]]; then
                minimap2 -ax "$MM2_PRESET" -I "$MM2_INDEX_BATCH" -t "$MM2_T" \
                         "$REF" "$READ1" "$READ2" \
                    2> "$LOG_DIR/${SAMPLE}_minimap2.log" \
                  | gawk -v minid="$MIN_ALN_ID" '
                        /^@/      { print; next }
                        $6 == "*" { print; next }   # unmapped; mate may have mapped
                        {
                            nm = -1
                            for (i = 12; i <= NF; i++)
                                if ($i ~ /^NM:i:/) { nm = substr($i, 6) + 0; break }
                            aln = 0; cig = $6
                            while (match(cig, /^[0-9]+[MIDNSHP=X]/)) {
                                op = substr(cig, RLENGTH, 1)
                                n  = substr(cig, 1, RLENGTH - 1) + 0
                                if (op ~ /[M=XID]/) aln += n
                                cig = substr(cig, RLENGTH + 1)
                            }
                            if (nm < 0 || aln == 0) next
                            if ((aln - nm) / aln >= minid) print
                        }' \
                  | samtools view -@ "$VIEW_T" -bh -G 12 -F 0x900 "${MAPQ_ARGS[@]}" - \
                  | samtools sort -@ "$SORT_T" -o "$BAM" -
            else
                minimap2 -ax "$MM2_PRESET" -I "$MM2_INDEX_BATCH" -t "$MM2_T" \
                         "$REF" "$READ1" "$READ2" \
                    2> "$LOG_DIR/${SAMPLE}_minimap2.log" \
                  | samtools view -@ "$VIEW_T" -bh -G 12 -F 0x900 \
                           "${MAPQ_ARGS[@]}" "${FILTER_ARGS[@]}" - \
                  | samtools sort -@ "$SORT_T" -o "$BAM" -
            fi
            samtools index -@ "$SORT_T" "$BAM"
            conda_off "$MINIMAP_ENV"
            END=$(date +%s)
            echo "  🕒 Mapping completed in $(format_duration $((END - START)))"
            touch "$MAP_DONE"
        fi

        # --- Step 2: extract mapped pairs ---
        BR1="$SDIR/${SAMPLE}_baited_R1.fastq.gz"
        BR2="$SDIR/${SAMPLE}_baited_R2.fastq.gz"
        BS="$SDIR/${SAMPLE}_baited_singletons.fastq.gz"
        EXTRACT_DONE="$LOG_DIR/${SAMPLE}_extract.done"

        if [[ -f "$EXTRACT_DONE" ]]; then
            echo "  ✅ Skipping extraction (done)"
        else
            conda_on "$MINIMAP_ENV"
            # The BAM already holds SEQ and QUAL, and -G 12 above kept both
            # mates whenever either one mapped, so read them straight out of it.
            # collate groups mates by name (samtools fastq needs name-grouped
            # input); it also reverse-complements reverse-strand records back
            # to original orientation automatically.
            samtools collate -@ "$SORT_T" -u -O "$BAM" "$SDIR/.collate_tmp" \
              | samtools fastq -@ "$VIEW_T" -n \
                    -1 "$BR1" -2 "$BR2" \
                    -0 /dev/null -s "$BS" - \
                    > /dev/null 2> "$LOG_DIR/${SAMPLE}_fastq.log"
            conda_off "$MINIMAP_ENV"
            rm -f "$SDIR/.collate_tmp"*
            if [[ ! -s "$BR1" ]]; then
                echo "  ⚠️  Nothing extracted — no reads mapped"
                exit 0
            fi
            touch "$EXTRACT_DONE"
        fi

        [[ -s "$BR1" ]] || { echo "  ⚠️  No baited reads on disk"; exit 0; }
        [[ "$ASSEMBLE" == "1" ]] || exit 0

        # --- Step 3: assemble with SPAdes ---
        ASM_DIR="$SDIR/spades"
        RAW_SCAFFOLDS="$ASM_DIR/scaffolds.fasta"
        FINAL_CONTIGS="$SDIR/${SAMPLE}_baited_contigs.fasta"
        ASM_DONE="$LOG_DIR/${SAMPLE}_spades.done"

        if [[ -f "$ASM_DONE" ]]; then
            echo "  ✅ Skipping SPAdes (done)"
        else
            START=$(date +%s)
            conda_on "$SPADES_ENV"
            if [[ -f "$ASM_DIR/params.txt" ]]; then
                echo "  ♻️  Resuming interrupted SPAdes run..."
                SPADES_OK=0
                "$SPADES_PATH" --continue -o "$ASM_DIR" < /dev/null \
                    >> "$LOG_DIR/${SAMPLE}_spades.log" 2>&1 && SPADES_OK=1
            else
                echo "  🛠️  Assembling baited reads with SPAdes ${SPADES_MODE:-(plain)}..."
                rm -rf "$ASM_DIR"; mkdir -p "$ASM_DIR"
                SPADES_OK=0
                "$SPADES_PATH" $SPADES_MODE -1 "$BR1" -2 "$BR2" -o "$ASM_DIR" \
                    -t "$THREADS" -m "$SPADES_MEM" < /dev/null \
                    > "$LOG_DIR/${SAMPLE}_spades.log" 2>&1 && SPADES_OK=1
            fi
            conda_off "$SPADES_ENV"
            END=$(date +%s)
            if [[ "$SPADES_OK" == "1" ]]; then
                echo "  🕒 SPAdes completed in $(format_duration $((END - START)))"
                touch "$ASM_DONE"
            else
                echo "  ⚠️  SPAdes failed — see $LOG_DIR/${SAMPLE}_spades.log"
                echo "     (on a high-coverage single-target baited set try"
                echo "      SPADES_MODE=--isolate; for a mixed community try --meta)"
                exit 1
            fi
        fi

        # SPAdes has no minimum-length option, so filter here
        if [[ -s "$RAW_SCAFFOLDS" ]]; then
            conda_on "$SEQKIT_ENV"
            seqkit seq -m "$MIN_CONTIG_LEN" "$RAW_SCAFFOLDS" > "$FINAL_CONTIGS"
            seqkit stats -T "$FINAL_CONTIGS" > "$SDIR/${SAMPLE}_assembly_stats.tsv"
            conda_off "$SEQKIT_ENV"
            echo "  📦 $(grep -c '^>' "$FINAL_CONTIGS") contigs >= ${MIN_CONTIG_LEN} nt"
        else
            echo "  ⚠️  No scaffolds at $RAW_SCAFFOLDS"
        fi

        [[ "$KEEP_BAM" == "0" ]] && rm -f "$BAM" "$BAM.bai"
    ) || { echo "❌ $SAMPLE failed"
           echo "$(date '+%F %T') - $SAMPLE failed" >> "$FAILED_LOG"; }

done 3< <(tail -n +2 "$CSV_FILE" | tr -d '\r')

echo
echo "✅ Done."
echo "   Baited reads : $OUTPUT_DIR/<sample>/<sample>_baited_R{1,2}.fastq.gz"
echo "   Contigs      : $OUTPUT_DIR/<sample>/<sample>_baited_contigs.fasta"
[[ -s "$FAILED_LOG" ]] && echo "   ⚠️  Failures: $FAILED_LOG"
exit 0