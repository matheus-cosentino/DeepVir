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

#######################################################################################
# --- Default DIAMOND DB (RVDB protein FASTA): download > dedup > linclust > makedb --- #
#######################################################################################
# Runs on first use only, when no external/pre-existing DIAMOND DB is present
# in resources/diamond/. RVDB headers: >acc|p_bank|p_acc|n_bank|n_acc|descr[sp]

rule download_rvdb_prot_fasta:
  """Step 1/4: download the RVDB protein FASTA (xz-compressed)."""
  output:
    xz = temp(os.path.join(RESOURCES_DIR, "diamond", "U-RVDBv32.0-prot.fasta.xz"))
  params:
    db_dir = os.path.join(RESOURCES_DIR, "diamond"),
    url = "https://rvdb-prot.pasteur.fr/files/U-RVDBv32.0-prot.fasta.xz"
  log:
    os.path.join(LOG_DIR, "workflow", "download_rvdb_prot_fasta.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "download_rvdb_prot_fasta", "download_rvdb_prot_fasta.tsv")
  conda:
    DOWNLOAD
  shell:
    """
    mkdir -p "$(dirname "{log}")"
    exec > "{log}" 2>&1
    set -euo pipefail
    if [ -L "{params.db_dir}" ] || [ -f "{params.db_dir}" ]; then
        if [ ! -d "{params.db_dir}" ]; then
            echo "[INFO] Removing broken symlink or file at {params.db_dir}..."
            rm -f "{params.db_dir}"
        fi
    fi
    mkdir -p "{params.db_dir}"
    echo "[INFO] No external DIAMOND DB found. Downloading default RVDB protein FASTA..."
    rm -f "{output.xz}"
    if command -v wget >/dev/null 2>&1; then
        wget "{params.url}" -O "{output.xz}"
    else
        curl -sSL "{params.url}" -o "{output.xz}"
    fi
    echo "[INFO] Download complete: {output.xz}"
    """

rule dedup_rvdb_prot_fasta:
  """Step 2/4: stream-decompress and remove 100% identical protein sequences with low RAM using seqkit."""
  input:
    xz = rules.download_rvdb_prot_fasta.output.xz
  output:
    fasta = temp(os.path.join(RESOURCES_DIR, "diamond", "U-RVDBv32.0-prot_dedup100.fasta"))
  log:
    os.path.join(LOG_DIR, "workflow", "dedup_rvdb_prot_fasta.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "dedup_rvdb_prot_fasta", "dedup_rvdb_prot_fasta.tsv")
  conda:
    DIAMOND
  shell:
    """
    mkdir -p "$(dirname "{log}")"
    exec > "{log}" 2>&1
    set -euo pipefail
    echo "[INFO] Streaming {input.xz} through seqkit rmdup (100% identical protein deduplication)..."
    if command -v xz >/dev/null 2>&1; then
        xz -dc "{input.xz}" | seqkit rmdup -s -P -t protein -j {resources.threads} -o "{output.fasta}"
    else
        seqkit rmdup -s -P -t protein -j {resources.threads} "{input.xz}" -o "{output.fasta}"
    fi
    if [ ! -s "{output.fasta}" ]; then
        echo "[ERROR] Deduplicated FASTA is empty: {output.fasta}"
        exit 1
    fi
    echo "[INFO] Exact deduplication complete: {output.fasta}"
    """

rule linclust_rvdb_prot_fasta:
  """Step 3/4: cluster deduplicated RVDB proteins at 90% approximate identity using DIAMOND linclust."""
  input:
    fasta = rules.dedup_rvdb_prot_fasta.output.fasta
  output:
    fasta = temp(os.path.join(RESOURCES_DIR, "diamond", "U-RVDBv32.0-prot_nr90.fasta")),
    clstr = temp(os.path.join(RESOURCES_DIR, "diamond", "U-RVDBv32.0-prot_nr90.tsv"))
  params:
    approx_id = 90,      # 90% approximate sequence identity threshold
    member_cover = 80    # 80% minimum coverage of cluster member sequence
  log:
    os.path.join(LOG_DIR, "workflow", "linclust_rvdb_prot_fasta.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "linclust_rvdb_prot_fasta", "linclust_rvdb_prot_fasta.tsv")
  conda:
    DIAMOND
  shell:
    """
    mkdir -p "$(dirname "{log}")"
    exec > "{log}" 2>&1
    set -euo pipefail

    DIAMOND_TMP="${{TMPDIR:-${{SNAKEMAKE_SHADOW_DIR:-/tmp}}}}/rvdb_linclust_$$"
    mkdir -p "$DIAMOND_TMP"
    trap 'rm -rf "$DIAMOND_TMP"' EXIT

    # Use ~75% of allocated job RAM as DIAMOND's soft memory cap (minimum 4G)
    MEM_LIMIT_G=$(( {resources.mem_mb} * 3 / 4000 ))
    if [ "$MEM_LIMIT_G" -lt 4 ]; then
        MEM_LIMIT_G=4
    fi

    echo "[INFO] Running diamond linclust on {input.fasta} (approx-id: {params.approx_id}, member-cover: {params.member_cover}, -M ${{MEM_LIMIT_G}}G, threads: {resources.threads})..."
    echo "[INFO] Temporary directory: $DIAMOND_TMP"
    diamond --version

    diamond linclust \
      -d "{input.fasta}" \
      -o "{output.clstr}" \
      --approx-id {params.approx_id} \
      --member-cover {params.member_cover} \
      -M "${{MEM_LIMIT_G}}G" \
      --threads {resources.threads} \
      --tmpdir "$DIAMOND_TMP"

    REP_IDS="$DIAMOND_TMP/rep_ids.txt"
    echo "[INFO] Extracting unique representative IDs..."
    LC_ALL=C cut -f1 "{output.clstr}" \
      | LC_ALL=C sort -u -S 2G -T "$DIAMOND_TMP" \
      > "$REP_IDS"

    N_REPS=$(wc -l < "$REP_IDS")
    echo "[INFO] Unique cluster representatives: $N_REPS"

    echo "[INFO] Fetching representative sequences with seqkit grep..."
    seqkit grep -t protein -j {resources.threads} -f "$REP_IDS" "{input.fasta}" -o "{output.fasta}"

    N_EXTRACTED=$(grep -c '^>' "{output.fasta}" || true)
    echo "[INFO] Extracted representative sequences: $N_EXTRACTED"
    if [ "$N_EXTRACTED" -eq 0 ]; then
        echo "[ERROR] No representative sequences extracted into {output.fasta}"
        exit 1
    fi
    echo "[INFO] Redundancy reduction complete: {output.fasta}"
    """

rule makedb_rvdb_prot_diamond:
  """Step 4/4: build the default DIAMOND database (rvdb_prot.dmnd) from non-redundant FASTA."""
  input:
    fasta = rules.linclust_rvdb_prot_fasta.output.fasta
  output:
    dmnd = os.path.join(RESOURCES_DIR, "diamond", "rvdb_prot.dmnd")
  params:
    db_prefix = os.path.join(RESOURCES_DIR, "diamond", "rvdb_prot")
  log:
    os.path.join(LOG_DIR, "workflow", "makedb_rvdb_prot_diamond.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "makedb_rvdb_prot_diamond", "makedb_rvdb_prot_diamond.tsv")
  conda:
    DIAMOND
  shell:
    """
    mkdir -p "$(dirname "{log}")"
    exec > "{log}" 2>&1
    set -euo pipefail
    echo "[INFO] Building default DIAMOND database: {output.dmnd}"
    diamond makedb --in "{input.fasta}" -d "{params.db_prefix}" --threads {resources.threads}
    echo "[INFO] Default RVDB protein DIAMOND database ready at {output.dmnd}"
    """

rule filter_contigs_diamond:
  wildcard_constraints:
    tool = r"spades_k[\w]+|spades|megahit|flye|raven|medaka_flye|medaka_raven|pre_assembled"
  input:
    contigs = get_contigs_path
  output:
    filtered = temp(os.path.join(OUT_DIR, "{sample}", "diamond_{tool}", "{sample}_filter_contigs_diamond_{tool}.fasta"))
  params:
    min_len = config["diamond"]["min_contig_len"]
  log:
    os.path.join(LOG_DIR, "{sample}", "{sample}_filter_contigs_diamond_{tool}.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "filter_contigs_diamond", "{sample}_filter_contigs_diamond_{tool}.tsv")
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
    contigs = rules.filter_contigs_diamond.output.filtered,
    db_files = get_diamond_db_input
  output:
    daa = os.path.join(OUT_DIR, "{sample}", "diamond_{tool}", "{sample}_diamond_blastx_contigs_{tool}.daa"),
  params:
    db = get_diamond_db_name,
    db_dir = lambda wildcards: os.path.join(RESOURCES_DIR, "diamond"),
    max_target_seqs = config["diamond"]["max_target_seqs"],
    sensitivity = config["diamond"]["sensitivity"],
    block_size   = config["diamond"]["block_size"],
    index_chunks = config["diamond"]["index_chunks"]
  log:
    os.path.join(LOG_DIR, "{sample}", "{sample}_diamond_blastx_contigs_{tool}.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "diamond_blastx_contigs", "{sample}_diamond_blastx_contigs_{tool}.tsv")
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
    hits = os.path.join(OUT_DIR, "{sample}", "diamond_{tool}", "{sample}_diamond_view_contigs_{tool}.txt"),
  params:
    outfmt = config["diamond"]["outfmt"],
  log:
    os.path.join(LOG_DIR, "{sample}", "{sample}_diamond_view_contigs_{tool}.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "diamond_view_contigs", "{sample}_diamond_view_contigs_{tool}.tsv")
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
    extra = get_denovo_unpaired,
    db_files = get_diamond_db_input
  output:
    daa = os.path.join(OUT_DIR, "{sample}", "diamond_reads", "{sample}_diamond_blastx_reads.daa"),
  params:
    db = get_diamond_db_name,
    db_dir = lambda wildcards: os.path.join(RESOURCES_DIR, "diamond"),
    max_target_seqs = config["diamond"]["max_target_seqs"],
    sensitivity   = config["diamond"]["sensitivity"],
    block_size    = config["diamond"]["block_size"],
    index_chunks  = config["diamond"]["index_chunks"]
  log:
    os.path.join(LOG_DIR, "{sample}", "{sample}_diamond_blastx_reads.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "diamond_blastx_reads", "{sample}_diamond_blastx_reads.tsv")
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
    
    # Diamond supports a maximum of 2 query files in blastx mode, so we concatenate the inputs.
    # To avoid issues with concatenated gzip streams (multiple members), we decompress them on the fly.
    QUERY_FILE="$DIAMOND_TMP/merged_queries.fastq"
    if [[ "{input.r1}" == *.gz ]]; then
        gzip -cd {input.r1} {input.r2} {input.extra} > "$QUERY_FILE"
    else
        cat {input.r1} {input.r2} {input.extra} > "$QUERY_FILE"
    fi
    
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
    hits = os.path.join(OUT_DIR, "{sample}", "diamond_reads", "{sample}_diamond_view_reads.txt"),
  params:
    outfmt = config["diamond"]["outfmt"],
  log:
    os.path.join(LOG_DIR, "{sample}", "{sample}_diamond_view_reads.log")
  benchmark:
    os.path.join(OUT_DIR, "benchmarks", "diamond_view_reads", "{sample}_diamond_view_reads.tsv")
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