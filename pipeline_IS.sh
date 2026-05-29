#!/usr/bin/env bash

set -euo pipefail

# =============================================================================
# CONFIGURATIE
# =============================================================================
DBprot="/mnt/lely_DB/COMMUNITY_CONTRIBUTED/harde004/ISfinder/IS_final.faa"
DBbakta="/mnt/lely_archive/harde004/backup/backup-2025/NGS-25-FA/ref/db-light"
ISFINDER_FNA="/mnt/lely_DB/COMMUNITY_CONTRIBUTED/harde004/ISfinder/IS.fna"
ISFINDER_BLAST_DB="/mnt/lely_DB/COMMUNITY_CONTRIBUTED/harde004/ISfinder/IS_blast_db"

DIR_ASSEMBLIES="assemblies"
DIR_DNAAPLER="dnaapler_out"
DIR_ISESCAN="isescan_out"
DIR_BAKTA="bakta_out"
DIR_RESULTS="results"
DIR_SCRIPTS="scripts"

THREADS=4
LOGFILE="pipeline_IS_$(date +%Y%m%d_%H%M%S).log"

# =============================================================================
# INITIALISATIE
# =============================================================================
exec > >(tee -i "$LOGFILE") 2>&1

echo "========================================================================="
echo " IS Element Pipeline: Dnaapler → ISEScan → Bakta → BLAST alias → Database"
echo " Host: $(hostname) | Datum: $(date)"
echo "========================================================================="

eval "$(conda shell.bash hook)"

for dep in "$DBprot" "$DBbakta" "$ISFINDER_FNA" "samples.txt" \
           "${DIR_SCRIPTS}/01_parse_IS.py" \
           "${DIR_SCRIPTS}/02_build_alias.py"; do
    [ ! -e "$dep" ] && echo "[ERROR] Ontbreekt: $dep" >&2 && exit 1
done

mkdir -p "$DIR_DNAAPLER" "$DIR_ISESCAN" "$DIR_BAKTA" "$DIR_RESULTS"

# ISfinder BLAST database aanmaken indien nodig
if [ ! -f "${ISFINDER_BLAST_DB}.nhr" ]; then
    echo "[INIT] ISfinder BLAST database aanmaken..."
    conda activate bakta
    makeblastdb \
        -in "$ISFINDER_FNA" \
        -dbtype nucl \
        -out "$ISFINDER_BLAST_DB" \
        -title "ISfinder_nucl" > /dev/null 2>&1
    conda deactivate
    echo "[INIT] ISfinder BLAST database klaar"
fi

# Master database header — alleen aanmaken als nieuw
MASTER="${DIR_RESULTS}/master_IS_database.tsv"
if [ ! -f "$MASTER" ]; then
    printf "isolaat\tspecies\tIS_familie\tIS_cluster\tIS_alias\tcontig\t"   > "$MASTER"
    printf "isBegin\tisEnd\tisLen\tstrand\ttype\tscore\tevalue\tncopy\t"    >> "$MASTER"
    printf "orfBegin\torfEnd\ttir\t"                                        >> "$MASTER"
    printf "id_voor\tproduct_voor\tlocus_voor\tafstand_voor\t"              >> "$MASTER"
    printf "id_na\tproduct_na\tlocus_na\tafstand_na\n"                      >> "$MASTER"
fi

# =============================================================================
# HOOFDLOOP
# =============================================================================
while read -r sample || [ -n "$sample" ]; do
    [[ -z "$sample" || "$sample" =~ ^# ]] && continue

    SPECIES=$(echo "$sample" | cut -d'-' -f1)

    echo "------------------------------------------------------------------------"
    echo "[SAMPLE] $sample | Species: $SPECIES"
    echo "------------------------------------------------------------------------"

    ASSEMBLY="${DIR_ASSEMBLIES}/${sample}/autocycler_out/consensus_assembly.fasta"
    if [ ! -f "$ASSEMBLY" ]; then
        echo "[WARNING] Assembly niet gevonden: $ASSEMBLY — overslaan"
        continue
    fi

    # -------------------------------------------------------------------------
    # STAP 1: Dnaapler — heroriëntatie op dnaA
    # -------------------------------------------------------------------------
    DNAAPLER_OUT="${DIR_DNAAPLER}/${sample}"
    REORIENTED="${DNAAPLER_OUT}/${sample}_reoriented.fasta"

    if [ -f "$REORIENTED" ]; then
        echo "[DNAAPLER] Al gedaan: $REORIENTED"
    else
        echo "[DNAAPLER] Heroriënteren op dnaA..."
        conda activate bakta
        mkdir -p "$DNAAPLER_OUT"
        dnaapler chromosome \
            -i "$ASSEMBLY" \
            -o "$DNAAPLER_OUT" \
            -p "$sample" \
            -t "$THREADS" \
            --force
        conda deactivate
        [ ! -f "$REORIENTED" ] && \
            echo "[ERROR] Dnaapler mislukt" >&2 && continue
    fi

    # -------------------------------------------------------------------------
    # STAP 2: ISEScan — alle IS elementen
    # -------------------------------------------------------------------------
    ISESCAN_OUT="${DIR_ISESCAN}/${sample}"
    ISESCAN_TSV="${ISESCAN_OUT}/${sample}/${sample}_reoriented.fasta.tsv"
    ISESCAN_FNA="${ISESCAN_OUT}/${sample}/${sample}_reoriented.fasta.is.fna"

    if [ -f "$ISESCAN_TSV" ]; then
        echo "[ISESCAN] Al gedaan: $ISESCAN_TSV"
    else
        echo "[ISESCAN] Scannen op IS elementen..."
        conda activate ISEScan
        mkdir -p "$ISESCAN_OUT"
        REORIENTED_ABS=$(realpath "$REORIENTED")
        ISESCAN_OUT_ABS=$(realpath "$ISESCAN_OUT")
        cd "$ISESCAN_OUT_ABS"
        isescan.py \
            --seqfile "$REORIENTED_ABS" \
            --output "$ISESCAN_OUT_ABS" \
            --nthread "$THREADS"
        cd - > /dev/null
        conda deactivate
        [ ! -f "$ISESCAN_TSV" ] && \
            echo "[ERROR] ISEScan output niet gevonden" >&2 && continue
    fi

    NHITS=$(tail -n +2 "$ISESCAN_TSV" | wc -l)
    echo "[INFO] IS hits gevonden: $NHITS"
    echo "[INFO] Families:"
    tail -n +2 "$ISESCAN_TSV" | awk -F'\t' '{print "  " $2}' | \
        sort | uniq -c | sort -rn

    # -------------------------------------------------------------------------
    # STAP 3: Bakta — annotatie
    # -------------------------------------------------------------------------
    GFF="${DIR_BAKTA}/${sample}/${sample}.gff3"

    if [ -f "$GFF" ]; then
        echo "[BAKTA] Al gedaan: $GFF"
    else
        echo "[BAKTA] Annotatie starten..."
        conda activate bakta
        mkdir -p "${DIR_BAKTA}/${sample}"
        bakta \
            --db "$DBbakta" \
            --proteins "$DBprot" \
            --prefix "$sample" \
            --output "${DIR_BAKTA}/${sample}" \
            --threads 1 \
            --force \
            -f "$REORIENTED"
        conda deactivate
    fi

    GFF_CONTIG=$(grep "^##sequence-region" "$GFF" | awk 'NR==1{print $2}')

    # -------------------------------------------------------------------------
    # STAP 4: BLAST ISEScan sequenties tegen ISfinder → aliassen
    # -------------------------------------------------------------------------
    BLAST_ALIAS="${DIR_RESULTS}/${sample}_IS_blast_aliases.tsv"

    if [ -f "$BLAST_ALIAS" ] && [ -s "$BLAST_ALIAS" ]; then
        echo "[BLAST] Aliassen al bepaald: $BLAST_ALIAS"
    else
        echo "[BLAST] ISfinder alias lookup via BLAST..."
        conda activate bakta
        blastn \
            -query "$ISESCAN_FNA" \
            -db "$ISFINDER_BLAST_DB" \
            -outfmt "6 qseqid sseqid pident length qcovs evalue bitscore" \
            -max_target_seqs 1 \
            -num_threads "$THREADS" \
            -out "$BLAST_ALIAS"
        conda deactivate
        echo "[INFO] $(wc -l < "$BLAST_ALIAS") BLAST alias hits"
    fi

    # -------------------------------------------------------------------------
    # STAP 5: Koppeling ISEScan + Bakta → flanking genen
    # -------------------------------------------------------------------------
    SAMPLE_RESULTS="${DIR_RESULTS}/${sample}_IS_hits.tsv"

    if [ -f "$SAMPLE_RESULTS" ]; then
        echo "[PARSE] Al gedaan: $SAMPLE_RESULTS"
    else
        echo "[PARSE] Flanking genen koppelen..."
        conda activate bakta
        python3 "${DIR_SCRIPTS}/01_parse_IS.py" \
            "$sample" \
            "$ISESCAN_TSV" \
            "$GFF" \
            "$GFF_CONTIG" \
            "$SAMPLE_RESULTS"
        conda deactivate
    fi

    # -------------------------------------------------------------------------
    # STAP 6: Aliassen toevoegen
    # -------------------------------------------------------------------------
    SAMPLE_ALIASED="${DIR_RESULTS}/${sample}_IS_hits_aliased.tsv"

    if [ -f "$SAMPLE_ALIASED" ]; then
        echo "[ALIAS] Al gedaan: $SAMPLE_ALIASED"
    else
        echo "[ALIAS] Aliassen koppelen..."
        conda activate bakta
        python3 "${DIR_SCRIPTS}/02_build_alias.py" \
            "$BLAST_ALIAS" \
            "$SAMPLE_RESULTS" \
            "$SAMPLE_ALIASED"
        conda deactivate
    fi

    # -------------------------------------------------------------------------
    # STAP 7: Toevoegen aan master database
    # -------------------------------------------------------------------------
    if grep -q "^${sample}	" "$MASTER" 2>/dev/null; then
        echo "[MASTER] $sample al in master database — overslaan"
    else
        tail -n +2 "$SAMPLE_ALIASED" >> "$MASTER"
        echo "[MASTER] $sample toegevoegd aan master database"
    fi

    echo "[INFO] Sample klaar: $NHITS hits → $SAMPLE_ALIASED"

done < samples.txt

# =============================================================================
# SAMENVATTING
# =============================================================================
echo "========================================================================="
echo " Pipeline afgerond: $(date)"
echo " Master database: $MASTER"
echo " Totaal rijen: $(tail -n +2 "$MASTER" | wc -l)"
echo ""
echo " IS hits per sample:"
awk -F'\t' 'NR>1 {count[$1]++} END {
    for(s in count) print "  " s": " count[s]
}' "$MASTER" | sort

echo ""
echo " IS families over alle isolaten:"
awk -F'\t' 'NR>1 {count[$3]++} END {
    for(f in count) print "  " count[f] "\t" f
}' "$MASTER" | sort -rn

echo ""
echo " IS aliassen gevonden:"
awk -F'\t' 'NR>1 && $5!="PENDING" && $5!="" {count[$5]++} END {
    for(a in count) print "  " count[a] "\t" a
}' "$MASTER" | sort -rn

echo ""
echo " IS987/IS6110 posities:"
awk -F'\t' 'NR>1 && $5=="IS987" {
    print "  " $1 "\t" $7 "-" $8 "\t" $10 "\t" $19 "\t" $23
}' "$MASTER" | sort

echo "========================================================================="