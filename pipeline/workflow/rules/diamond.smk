###################################################################################
#                       workflow/rules/diamond.smk                                #
#                         MSc. Matheus Cosentino                                  # 
###################################################################################
#                                                                                 #
#         ████  █████ █████ ████  █   █ ███ ████                                  #
#         █░░░█ █░░░░░█░░░░░█░░░█ █░  █░ █░░█░░░█                                 #
#         █░░░█░████░░████░░████░░█░░ █░░█░░████░░                                #
#         █░░ █░█░░░░ █░░░░ █░░░░ ░█░█ ░░█░░█░░█░ ░                               #
#         ████ ░█████░█████░█░░░░░  █ ░ ███░█░░░█░                                #
#          ░░░░ ░░░░░░ ░░░░░ ░░      ░ ░ ░░░ ░░  ░                                 #
#           ░░░░  ░░░░░ ░░░░░ ░       ░   ░░░ ░   ░                                #
#                                                                                 #
###################################################################################
#                         version: 1.0  |  09.2026                              #
###################################################################################

rule filter_contigs_diamond:
  wildcard_constraints:
    tool = r"spades_k[\w]+|spades|megahit|flye|raven|medaka_flye|medaka_raven|pre_assembled"
  input:
    contigs = get_contigs_path
  output:
    filtered = temp(os.path.join(OUT_DIR, "{sample}", "diamond_{tool}", "{sample}_{tool}_filtered_contigs.fasta"))
  params:
    min_len = config["diamond"]["min_contig_len"]
  log:
    os.path.join(OUT_DIR, "{sample}", "log", "filter_contigs_{tool}_{sample}.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "filter_contigs_diamond", "{sample}_{tool}.tsv")
  conda:
    DIAMOND

  shell:
    """
    seqkit seq -m {params.min_len} {input.contigs} > {output.filtered} 2> {log}
    """

rule diamond_blastx_contigs:
  wildcard_constraints:
    tool = r"spades_k[\w]+|spades|megahit|flye|raven|medaka_flye|medaka_raven|pre_assembled"
  input:
    contigs = rules.filter_contigs_diamond.output.filtered
  output:
    daa = os.path.join(OUT_DIR, "{sample}", "diamond_{tool}", "{sample}_{tool}_report.daa"),
  params:
    db = get_diamond_db_name,
    db_dir = lambda wildcards: os.path.join(RESOURCES_DIR, "diamond"),
    max_target_seqs = config["diamond"]["max_target_seqs"],
    sensitivity = config["diamond"]["sensitivity"],
    block_size   = config["diamond"]["block_size"],
    index_chunks = config["diamond"]["index_chunks"]
  log:
    os.path.join(OUT_DIR, "{sample}", "log", "diamond_{tool}_{sample}.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "diamond_blastx_contigs", "{sample}_{tool}.tsv")
  conda:
    DIAMOND
  shadow:
    "minimal"
  shell:
    """
    exec > {log} 2>&1    
    echo "[INFO] Starting Diamond BlastX for Contigs (outfmt 100 / DAA)..."
    echo "[INFO] Input: {input.contigs}"
    
    DB_PATH="{params.db_dir}/{params.db}"
    
    echo "[INFO] Diamond Version:"
    diamond --version
    
    if [ ! -f "$DB_PATH" ] && [ ! -f "$DB_PATH.dmnd" ]; then
        echo "[ERROR] Diamond database not found at: $DB_PATH"
        exit 1
    fi

    # Garante que o TMPDIR exportado pelo DeepVir.sh ou o do sistema será usado
    # Fallback para o shadow dir do Snakemake, ou /tmp local do nó caso a variável falhe
    DIAMOND_TMP="${{TMPDIR:-${{SNAKEMAKE_SHADOW_DIR:-/tmp}}}}"
    mkdir -p "$DIAMOND_TMP"
    
    echo "[INFO] DB: $DB_PATH"
    echo "[INFO] Using Temporary Directory: $DIAMOND_TMP"
    
    diamond blastx \
      --query {input.contigs} \
      --db "$DB_PATH" \
      --out {output.daa} \
      --threads {resources.threads} \
      --outfmt 100 \
      --max-target-seqs {params.max_target_seqs} \
      {params.sensitivity} \
      --block-size {params.block_size} \
      --index-chunks {params.index_chunks} \
      --tmpdir "$DIAMOND_TMP"
    """

rule diamond_view_contigs:
  wildcard_constraints:
    tool = r"spades_k[\w]+|spades|megahit|flye|raven|medaka_flye|medaka_raven|pre_assembled"
  input:
    daa = rules.diamond_blastx_contigs.output.daa
  output:
    hits = os.path.join(OUT_DIR, "{sample}", "diamond_{tool}", "{sample}_{tool}_report.txt"),
  params:
    outfmt = config["diamond"]["outfmt"],
  log:
    os.path.join(OUT_DIR, "{sample}", "log", "diamond_view_{tool}_{sample}.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "diamond_view_contigs", "{sample}_{tool}.tsv")
  conda:
    DIAMOND
  shell:
    """
    exec > {log} 2>&1
    echo "[INFO] Converting DAA to tabular format (outfmt {params.outfmt})..."
    echo "[INFO] Input DAA: {input.daa}"

    diamond view \
      --daa {input.daa} \
      --outfmt {params.outfmt} \
      --out {output.hits} \
      --threads {resources.threads}

    echo "[INFO] Done. Output: {output.hits}"
    """


rule diamond_blastx_reads:
  input:
    r1 = get_denovo_r1,
    r2 = get_denovo_r2,
    extra = get_denovo_unpaired
  output:
    daa = os.path.join(OUT_DIR, "{sample}", "diamond_reads", "{sample}_reads_report.daa"),
  params:
    db = get_diamond_db_name,
    db_dir = lambda wildcards: os.path.join(RESOURCES_DIR, "diamond"),
    max_target_seqs = config["diamond"]["max_target_seqs"],
    sensitivity   = config["diamond"]["sensitivity"],
    block_size    = config["diamond"]["block_size"],
    index_chunks  = config["diamond"]["index_chunks"]
  log:
    os.path.join(OUT_DIR, "{sample}", "log", "diamond_reads_{sample}.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "diamond_blastx_reads", "{sample}.tsv")
  conda:
    DIAMOND
  shadow:
    "shallow"
  shell:
    """
    exec > {log} 2>&1    
    echo "[INFO] Starting Diamond BlastX for Reads (outfmt 100 / DAA)..."
    echo "[INFO] Input R1: {input.r1}"
    echo "[INFO] Input R2: {input.r2}"
    echo "[INFO] Input Extra: {input.extra}"
    
    DB_PATH="{params.db_dir}/{params.db}"
    
    echo "[INFO] Diamond Version:"
    diamond --version
    
    if [ ! -f "$DB_PATH" ] && [ ! -f "$DB_PATH.dmnd" ]; then
        echo "[ERROR] Diamond database not found at: $DB_PATH"
        exit 1
    fi

    # Garante que o TMPDIR exportado pelo DeepVir.sh ou o do sistema será usado
    # Fallback para o shadow dir do Snakemake, ou /tmp local do nó caso a variável falhe
    DIAMOND_TMP="${{TMPDIR:-${{SNAKEMAKE_SHADOW_DIR:-/tmp}}}}"
    mkdir -p "$DIAMOND_TMP"

    echo "[INFO] DB: $DB_PATH"
    echo "[INFO] Using Temporary Directory: $DIAMOND_TMP"
    
    # Diamond supports a maximum of 2 query files in blastx mode, so we merge inputs into a single FASTQ.
    # Handle each file individually (fixes single-end where input.r1 is empty and input.extra is .gz),
    # and sanitize 4-line FASTQ records to guard against truncated/corrupted records or missing EOF newlines.
    QUERY_FILE="$DIAMOND_TMP/{wildcards.sample}_$$_merged_queries.fastq"
    trap 'rm -f "$QUERY_FILE"' EXIT
    : > "$QUERY_FILE"

    for f in {input.r1} {input.r2} {input.extra}; do
        [ -s "$f" ] || continue
        echo "[INFO] Merging query file: $f"
        if [[ "$f" == *.gz ]]; then
            gzip -cd "$f"
        else
            cat "$f"
        fi | awk -v fname="$f" '
            BEGIN {{ state=0; dropped=0 }}
            {{
                sub(/\\r$/, "")
                if (state == 0) {{
                    if (substr($0, 1, 1) == "@") {{ h=$0; state=1 }}
                    else {{ dropped++ }}
                }} else if (state == 1) {{
                    seq=$0; state=2
                }} else if (state == 2) {{
                    if (substr($0, 1, 1) == "+") {{ plus=$0; state=3 }}
                    else {{
                        dropped++
                        if (substr($0, 1, 1) == "@") {{ h=$0; state=1 }} else {{ state=0 }}
                    }}
                }} else if (state == 3) {{
                    if (length($0) == length(seq) && length(seq) > 0) {{
                        print h
                        print seq
                        print plus
                        print $0
                    }} else {{
                        dropped++
                    }}
                    state=0
                }}
            }}
            END {{
                if (state != 0) dropped++
                if (dropped > 0) print "[WARNING] Skipped " dropped " malformed FASTQ line(s)/record(s) in " fname > "/dev/stderr"
            }}
        ' >> "$QUERY_FILE"
    done
    
    diamond blastx \
      --query "$QUERY_FILE" \
      --db "$DB_PATH" \
      --out {output.daa} \
      --threads {resources.threads} \
      --outfmt 100 \
      --max-target-seqs {params.max_target_seqs} \
      {params.sensitivity} \
      --block-size {params.block_size} \
      --index-chunks {params.index_chunks} \
      --tmpdir "$DIAMOND_TMP"
    """

rule diamond_view_reads:
  input:
    daa = rules.diamond_blastx_reads.output.daa
  output:
    hits = os.path.join(OUT_DIR, "{sample}", "diamond_reads", "{sample}_reads_report.txt"),
  params:
    outfmt = config["diamond"]["outfmt"],
  log:
    os.path.join(OUT_DIR, "{sample}", "log", "diamond_view_reads_{sample}.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "diamond_view_reads", "{sample}.tsv")
  conda:
    DIAMOND
  shell:
    """
    exec > {log} 2>&1
    echo "[INFO] Converting DAA to tabular format (outfmt {params.outfmt})..."
    echo "[INFO] Input DAA: {input.daa}"

    diamond view \
      --daa {input.daa} \
      --outfmt {params.outfmt} \
      --out {output.hits} \
      --threads {resources.threads}

    echo "[INFO] Done. Output: {output.hits}"
    """