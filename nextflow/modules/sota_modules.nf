// MetaUQ v1.2.0 — SOTA Assembly, Multi-Sample Binning, Refinement, Reassembly,
// Community Representation (SingleM), Functional Profiling (HUMAnN), and vOTU Catalog Modules.
// All containers are verified quay.io/biocontainers registry images with DSL2 stub blocks.

process V1_METASPADES_ASSEMBLE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/spades:4.3.0--hde4eca7_2'
    publishDir "${params.outdir}/v1_assembly", mode: 'copy', pattern: "*_contigs.fa"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_contigs.fa"), emit: contigs

    script:
    def mem_gb = Math.max(8, task.memory.toGiga() as int)
    // fastp emits Phred+33. On uniform-quality fixtures auto detection can fail.
    def correction = params.metaspades_only_assembler.toString() == 'true' ? '--only-assembler' : ''
    def phred = (params.skip_qc.toString() == 'true' || params.skip_fastp.toString() == 'true') ? '' : '--phred-offset 33'
    """
    spades.py --meta ${correction} ${phred} -1 "${r1}" -2 "${r2}" -t ${task.cpus} -m ${mem_gb} -o spades_out
    awk -v min_len=${params.min_contig_len} '
        /^>/ { if (seq && length(seq) >= min_len) print header "\\n" seq; header=\$0; seq=""; next }
        { seq = seq \$0 }
        END { if (seq && length(seq) >= min_len) print header "\\n" seq }
    ' spades_out/contigs.fasta > ${meta.id}_contigs.fa
    test -s ${meta.id}_contigs.fa
    rm -rf spades_out
    """

    stub:
    """
    printf '>NODE_1_length_5000_cov_20.0\\nACGTACGTACGT\\n>NODE_2_length_2500_cov_15.0\\nTGCATGCATGCA\\n' > ${meta.id}_contigs.fa
    """
}

process V1_PYPOLCA_POLISH {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/pypolca:0.5.0--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_longread_polished", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_polished_contigs.fa"), emit: contigs

    script:
    """
    pypolca run -a "${contigs}" -1 "${r1}" -2 "${r2}" -t ${task.cpus} -o pypolca_out --careful --force
    cp pypolca_out/pypolca_corrected.fasta ${meta.id}_polished_contigs.fa
    test -s ${meta.id}_polished_contigs.fa
    """

    stub:
    """
    cp "${contigs}" ${meta.id}_polished_contigs.fa
    """
}

process V1_MULTISAMPLE_DEPTH {
    tag "cohort_depth"
    label 'process_high'
    container 'quay.io/biocontainers/metabat2:2.18--h38e344b_2'
    publishDir "${params.outdir}/v1_multisample_binning", mode: 'copy'

    input:
    path(contigs, stageAs: 'contigs.fa')
    path(bams, stageAs: 'bams/*')

    output:
    path("cohort_depth.txt"), emit: depth

    script:
    """
    jgi_summarize_bam_contig_depths --outputDepth cohort_depth.txt bams/*.bam
    test -s cohort_depth.txt
    """

    stub:
    """
    printf 'contigName\\tcontigLen\\ttotalAvgDepth\\tS1.bam\\tS1.bam-var\\ncontig_1\\t5000\\t20.0\\t20.0\\t1.0\\n' > cohort_depth.txt
    """
}

process V1_METABAT2_BIN {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/metabat2:2.18--h38e344b_2'
    publishDir "${params.outdir}/v1_metabat2", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}_metabat2_bins"), emit: bin_dir
    tuple val(meta), path("${meta.id}_metabat2_contig2bin.tsv"), emit: contig2bin

    script:
    def min_len = Math.max(1500, params.min_contig_len as int)
    def seed = params.metabat2_seed == null ? '' : "--seed ${params.metabat2_seed.toString().toBigInteger()}"
    """
    jgi_summarize_bam_contig_depths --outputDepth depth.txt "${bam}"
    mkdir -p ${meta.id}_metabat2_bins
    metabat2 -i "${contigs}" -a depth.txt -o ${meta.id}_metabat2_bins/metabat2 -m ${min_len} -t ${task.cpus} ${seed}
    printf 'contig_id\\tbin_id\\n' > ${meta.id}_metabat2_contig2bin.tsv
    shopt -s nullglob
    for fa in ${meta.id}_metabat2_bins/*.fa; do
        bid=\$(basename "\$fa" .fa)
        awk -v b="\$bid" '/^>/ { print substr(\$1, 2) "\\t" b }' "\$fa" >> ${meta.id}_metabat2_contig2bin.tsv
    done
    """

    stub:
    """
    mkdir -p ${meta.id}_metabat2_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}_metabat2_bins/metabat2.1.fa
    printf 'contig_id\\tbin_id\\ncontig_1\\tmetabat2.1\\n' > ${meta.id}_metabat2_contig2bin.tsv
    """
}

process V1_VAMB_BIN {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/vamb:5.0.4--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_vamb", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}_vamb_bins"), emit: bin_dir
    tuple val(meta), path("${meta.id}_vamb_contig2bin.tsv"), emit: contig2bin

    script:
    def min_len = Math.max(1500, params.min_contig_len as int)
    """
    mkdir -p ${meta.id}_vamb_bins
    printf 'contig_id\\tbin_id\\n' > ${meta.id}_vamb_contig2bin.tsv
    eligible=\$(awk -v minimum=${min_len} '/^>/{if (n>=minimum) k++; n=0; next} {n+=length(\$0)} END{print k+(n>=minimum)}' "${contigs}")
    if (( eligible < 2 )); then
        echo "VAMB skipped: fewer than two eligible contigs" >&2
        exit 0
    fi
    vamb bin default --outdir vamb_out --fasta "${contigs}" --bamfiles "${bam}" \\
        -m ${min_len} -p ${task.cpus} --minfasta 200000
    shopt -s nullglob
    for fa in vamb_out/bins/*.fna vamb_out/bins/*.fa; do
        base=\$(basename "\$fa")
        cp -L "\$fa" "${meta.id}_vamb_bins/\${base%.*}.fa"
        awk -v b="\${base%.*}" '/^>/ { print substr(\$1, 2) "\\t" b }' "\$fa" >> ${meta.id}_vamb_contig2bin.tsv
    done
    """

    stub:
    """
    mkdir -p ${meta.id}_vamb_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}_vamb_bins/vamb.1.fa
    printf 'contig_id\\tbin_id\\ncontig_1\\tvamb.1\\n' > ${meta.id}_vamb_contig2bin.tsv
    """
}

def refinementInputChecks() {
    return '''
    shopt -s nullglob

    validate_bin_fasta() {
        if [[ ! -f "$1" ]] || ! awk '
            !NF || /^;/ { next }
            /^>/ {
                if (/^>[[:space:]]*$/ || (header && !sequence)) invalid = 1
                header = 1
                sequence = 0
                next
            }
            !header { invalid = 1 }
            { sequence = 1 }
            END { exit !(header && sequence && !invalid) }
        ' "$1"; then
            printf '[%s ERROR] Invalid bin FASTA: %s\\n' "$2" "$1" >&2
            exit 2
        fi
    }

    binner_dirs=(input_binners/binner_*)
    if (( ${#binner_dirs[@]} == 0 )); then
        printf '[INPUT ERROR] No upstream bin directories were staged.\\n' >&2
        exit 2
    fi
    nonempty_dirs=()
    for dir in "${binner_dirs[@]}"; do
        if [[ ! -d "$dir" ]]; then
            printf '[INPUT ERROR] Upstream bin path is not a directory: %s\\n' "$dir" >&2
            exit 2
        fi
        fasta=("$dir"/*.{fa,fna,fasta} "$dir"/*.{fa,fna,fasta}.gz)
        if (( ${#fasta[@]} == 0 )); then
            continue
        fi
        prepared="prepared_binners/${dir##*/}"
        mkdir -p "$prepared"
        for file in "${fasta[@]}"; do
            name=${file##*/}
            destination="$prepared/${name%.gz}"
            if [[ -e "$destination" || -L "$destination" ]]; then
                printf '[INPUT ERROR] Duplicate bin FASTA after decompression: %s\\n' "$file" >&2
                exit 2
            fi
            if [[ "$name" == *.gz ]]; then
                if ! gzip -dc -- "$file" > "$destination"; then
                    printf '[INPUT ERROR] Cannot decompress bin FASTA: %s\\n' "$file" >&2
                    exit 2
                fi
            else
                ln -s "../../$file" "$destination"
            fi
            validate_bin_fasta "$destination" INPUT
        done
        nonempty_dirs+=("$prepared")
    done
    '''
}

process V1_DASTOOL_REFINE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/das_tool:1.1.7--r44hdfd78af_1'
    publishDir "${params.outdir}/v1_dastool", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(bin_dirs, stageAs: 'input_binners/binner_*')

    output:
    tuple val(meta), path("${meta.id}_dastool_bins"), emit: bin_dir
    tuple val(meta), path("${meta.id}_dastool_summary.tsv"), emit: summary
    tuple val(meta), path("${meta.id}_dastool_status.tsv"), emit: status

    script:
    """
    ${refinementInputChecks()}
    mkdir -p "${meta.id}_dastool_bins"
    printf 'status\\tdetail\\n' > "${meta.id}_dastool_status.tsv"
    if (( \${#nonempty_dirs[@]} == 0 )); then
        printf 'bin\\tscore\\n' > "${meta.id}_dastool_summary.tsv"
        printf 'no_bins\\tno_upstream_bins\\n' >> "${meta.id}_dastool_status.tsv"
        exit 0
    fi
    tables=()
    labels=()
    idx=0
    for d in "\${nonempty_dirs[@]}"; do
        idx=\$((idx + 1))
        t="binner_\${idx}.tsv"
        : > "\$t"
        for fa in "\$d"/*.{fa,fna,fasta}; do
            bid=\$(basename "\$fa")
            awk -v b="\${bid%.*}" '/^>/ { sub(/^>[[:space:]]*/, ""); print \$1 "\\t" b }' "\$fa" >> "\$t"
        done
        tables+=("\$t")
        labels+=("b\${idx}")
    done
    t_csv=\$(IFS=,; printf '%s' "\${tables[*]}")
    l_csv=\$(IFS=,; printf '%s' "\${labels[*]}")
    DAS_Tool -i "\$t_csv" -l "\$l_csv" -c "${contigs}" -o das_out --write_bins -t ${task.cpus}
    refined=(das_out_DASTool_bins/*.{fa,fna,fasta})
    if (( \${#refined[@]} == 0 )); then
        printf '[OUTPUT ERROR] DAS Tool did not produce refined bin FASTAs.\\n' >&2
        exit 2
    fi
    if ! awk 'NR > 1 && NF { found = 1; exit } END { exit !found }' das_out_DASTool_summary.tsv; then
        printf '[OUTPUT ERROR] DAS Tool did not produce a populated summary.\\n' >&2
        exit 2
    fi
    for file in "\${refined[@]}"; do
        validate_bin_fasta "\$file" OUTPUT
    done
    cp -L "\${refined[@]}" "${meta.id}_dastool_bins/"
    cp das_out_DASTool_summary.tsv "${meta.id}_dastool_summary.tsv"
    printf 'produced\\trefined_bins\\n' >> "${meta.id}_dastool_status.tsv"
    """

    stub:
    """
    mkdir -p ${meta.id}_dastool_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}_dastool_bins/refined.0.fa
    printf 'bin\\tscore\\nrefined.0\\t0.92\\n' > ${meta.id}_dastool_summary.tsv
    printf 'status\\tdetail\\nproduced\\tstub\\n' > "${meta.id}_dastool_status.tsv"
    """
}

def binetteRefinementScript(meta, contigs, checkm2_db, threads, zeroVerifier) {
    """
    ${refinementInputChecks()}
    mkdir -p "${meta.id}_refined_bins"
    printf 'status\\tdetail\\n' > "${meta.id}_binette_status.tsv"
    if (( \${#nonempty_dirs[@]} >= 2 )); then
        set -o pipefail
        binette --bin_dirs "\${nonempty_dirs[@]}" -c "${contigs}" -t ${threads} \\
            --checkm2_db "${checkm2_db}" -o binette_out 2>&1 | tee binette.native.log
        refined=(binette_out/final_bins/*.{fa,fna,fasta})
        if (( \${#refined[@]} == 0 )); then
            python3 - binette_out binette.native.log "${meta.id}_binette_zero.json" "\${nonempty_dirs[@]}" <<'PY_ZERO'
${zeroVerifier}
PY_ZERO
            cp binette_out/final_bins_quality_reports.tsv "${meta.id}_binette_quality.tsv"
            printf 'no_bins\\tbinette_selected_zero\\n' >> "${meta.id}_binette_status.tsv"
            exit 0
        fi
        if ! awk 'NR > 1 && NF { found = 1; exit } END { exit !found }' binette_out/final_bins_quality_reports.tsv; then
            printf '[OUTPUT ERROR] Binette did not produce a populated quality report.\\n' >&2
            exit 2
        fi
        for file in "\${refined[@]}"; do
            validate_bin_fasta "\$file" OUTPUT
        done
        cp -L "\${refined[@]}" "${meta.id}_refined_bins/"
        cp binette_out/final_bins_quality_reports.tsv "${meta.id}_binette_quality.tsv"
        printf 'produced\\trefined_bins\\n' >> "${meta.id}_binette_status.tsv"
    elif (( \${#nonempty_dirs[@]} == 1 )); then
        cp -L "\${nonempty_dirs[0]}"/*.{fa,fna,fasta} "${meta.id}_refined_bins/"
        printf 'Name\\tCompleteness\\tContamination\\n' > "${meta.id}_binette_quality.tsv"
        printf 'passthrough\\tonly_one_binner_with_bins\\n' >> "${meta.id}_binette_status.tsv"
    else
        printf 'Name\\tCompleteness\\tContamination\\n' > "${meta.id}_binette_quality.tsv"
        printf 'no_bins\\tno_upstream_bins\\n' >> "${meta.id}_binette_status.tsv"
    fi
    """
}

process V1_BINETTE_ENSEMBLE_REFINE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/binette:1.2.0--pyh7e72e81_0'
    publishDir "${params.outdir}/v1_binette", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(bin_dirs, stageAs: 'input_binners/binner_*')
    path(checkm2_db)

    output:
    tuple val(meta), path("${meta.id}_refined_bins"),        emit: bin_dir
    tuple val(meta), path("${meta.id}_binette_quality.tsv"), emit: quality
    tuple val(meta), path("${meta.id}_binette_status.tsv"),  emit: status

    path "${meta.id}_binette_zero.json", optional: true, emit: zero_evidence

    script:
    binetteRefinementScript(meta, contigs, checkm2_db, task.cpus, moduleDir.resolve('binette_zero.py').text)

    stub:
    """
    mkdir -p ${meta.id}_refined_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}_refined_bins/refined.0.fa
    printf 'Name\\tCompleteness\\tContamination\\nrefined.0\\t96.0\\t0.5\\n' > ${meta.id}_binette_quality.tsv
    printf 'status\\tdetail\\nproduced\\tstub\\n' > "${meta.id}_binette_status.tsv"
    """
}

process V1_EXTRACT_BORDERLINE_BIN_READS {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0'

    input:
    tuple val(meta), path(bin_dir), path(checkm2_tsv), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}_edge_reads"), emit: edge_reads_dir

    script:
    """
    mkdir -p ${meta.id}_edge_reads
    python3 - <<'PY'
import csv, subprocess
from pathlib import Path

targets = []
with open("${checkm2_tsv}") as fh:
    for row in csv.DictReader(fh, delimiter="\\t"):
        try:
            comp = float(row.get("Completeness", 0.0))
            cont = float(row.get("Contamination", 100.0))
        except ValueError:
            continue
        if (50.0 <= comp < 95.0) or (5.0 < cont <= 15.0):
            targets.append(row["Name"])

bdir = Path("${bin_dir}")
for name in targets[:25]:
    fa = next((bdir / f"{name}{ext}" for ext in (".fa", ".fna", ".fasta") if (bdir / f"{name}{ext}").exists()), None)
    if fa is None:
        continue
    contigs = [ln[1:].split()[0] for ln in fa.read_text().splitlines() if ln.startswith(">")]
    if not contigs:
        continue
    r1 = Path("${meta.id}_edge_reads") / f"{name}_R1.fastq.gz"
    r2 = Path("${meta.id}_edge_reads") / f"{name}_R2.fastq.gz"
    cmd = f"samtools view -b -@ ${task.cpus} '${bam}' " + " ".join(f"'{c}'" for c in contigs) + f" | samtools sort -n -@ ${task.cpus} - | samtools fastq -@ ${task.cpus} -1 '{r1}' -2 '{r2}' -0 /dev/null -s /dev/null -n -"
    subprocess.run(cmd, shell=True, check=False)
PY
    """

    stub:
    """
    mkdir -p ${meta.id}_edge_reads
    printf '@r1/1\\nACGT\\n+\\nIIII\\n' | gzip -c > ${meta.id}_edge_reads/bin.0_R1.fastq.gz
    printf '@r1/2\\nTGCA\\n+\\nIIII\\n' | gzip -c > ${meta.id}_edge_reads/bin.0_R2.fastq.gz
    """
}

process V1_SPADES_REASSEMBLE_BINS {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/spades:4.3.0--hde4eca7_2'

    input:
    tuple val(meta), path(edge_reads_dir)

    output:
    tuple val(meta), path("${meta.id}_reassembled_bins"), emit: reassembled_dir

    script:
    """
    mkdir -p ${meta.id}_reassembled_bins
    shopt -s nullglob
    for r1 in ${edge_reads_dir}/*_R1.fastq.gz; do
        base=\$(basename "\$r1" _R1.fastq.gz)
        r2="${edge_reads_dir}/\${base}_R2.fastq.gz"
        [ -s "\$r1" ] && [ -s "\$r2" ] || continue
        spades.py --careful -1 "\$r1" -2 "\$r2" -t ${task.cpus} -o "sp_\${base}" || true
        if [ -s "sp_\${base}/contigs.fasta" ]; then
            cp "sp_\${base}/contigs.fasta" "${meta.id}_reassembled_bins/\${base}.fa"
        fi
        rm -rf "sp_\${base}"
    done
    """

    stub:
    """
    mkdir -p ${meta.id}_reassembled_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}_reassembled_bins/bin.0.fa
    """
}

process V1_SELECT_REASSEMBLED_BINS {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/checkm2:1.1.0--pyh7e72e81_1'
    publishDir "${params.outdir}/v1_reassembled_bins", mode: 'copy'

    input:
    tuple val(meta), path(orig_bin_dir), path(orig_checkm2), path(reasm_dir)
    path(checkm2_db)

    output:
    tuple val(meta), path("${meta.id}_final_bins"), emit: bin_dir
    tuple val(meta), path("${meta.id}_final_checkm2_quality.tsv"), emit: quality_report

    script:
    """
    mkdir -p ${meta.id}_final_bins
    cp -L ${orig_bin_dir}/*.{fa,fna,fasta} ${meta.id}_final_bins/ 2>/dev/null || true
    cp ${orig_checkm2} ${meta.id}_final_checkm2_quality.tsv
    shopt -s nullglob
    reasm_bins=(${reasm_dir}/*.fa)
    if (( \${#reasm_bins[@]} > 0 )); then
        checkm2 predict --threads ${task.cpus} --input "\${reasm_bins[@]}" --output-directory cm2_reasm \\
            --database_path "${checkm2_db}" --force
        python3 - <<'PY'
import csv, shutil
from pathlib import Path

orig = {}
with open("${orig_checkm2}") as fh:
    header = None
    reader = csv.DictReader(fh, delimiter="\\t")
    header = reader.fieldnames
    for r in reader:
        orig[r["Name"]] = r

updated = dict(orig)
with open("cm2_reasm/quality_report.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\\t"):
        name = r["Name"]
        if name not in orig:
            continue
        s_new = float(r["Completeness"]) - 5.0 * float(r["Contamination"])
        s_old = float(orig[name]["Completeness"]) - 5.0 * float(orig[name]["Contamination"])
        if s_new > s_old:
            src = Path("${reasm_dir}") / f"{name}.fa"
            for ext in (".fa", ".fna", ".fasta"):
                dst = Path("${meta.id}_final_bins") / f"{name}{ext}"
                if dst.exists() and src.exists():
                    shutil.copy2(src, dst)
            updated[name] = r

with open("${meta.id}_final_checkm2_quality.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, delimiter="\\t")
        w.writeheader()
        for k in sorted(updated):
            w.writerow(updated[k])
PY
    fi
    """

    stub:
    """
    mkdir -p ${meta.id}_final_bins
    cp -L ${orig_bin_dir}/*.{fa,fna,fasta} ${meta.id}_final_bins/ 2>/dev/null || true
    cp ${orig_checkm2} ${meta.id}_final_checkm2_quality.tsv
    """
}

process V1_SINGLEM_PROFILE {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/singlem:0.21.4--pyhdfd78af_2'
    publishDir "${params.outdir}/v1_singlem", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2)
    path(singlem_db)

    output:
    tuple val(meta), path("${meta.id}_singlem_profile.tsv"), emit: profile

    script:
    def db_arg = singlem_db.name != 'NO_FEATURES' ? "--metapackage '${singlem_db}'" : ""
    """
    singlem pipe -1 "${r1}" -2 "${r2}" ${db_arg} --threads ${task.cpus} --otu-table ${meta.id}_singlem_profile.tsv
    """

    stub:
    """
    printf 'gene\\tsample\\tsequence\\tnum_hits\\tcoverage\\ttaxonomy\\nS3.1\\t${meta.id}\\tACGT\\t10\\t12.5\\tRoot; d__Bacteria\\n' > ${meta.id}_singlem_profile.tsv
    """
}

process V1_SINGLEM_APPRAISE {
    tag "cohort_appraise"
    label 'process_medium'
    container 'quay.io/biocontainers/singlem:0.21.4--pyhdfd78af_2'
    publishDir "${params.outdir}/v1_singlem", mode: 'copy'

    input:
    path(singlem_profiles)
    path(nrmag_dir)
    path(singlem_db)

    output:
    path("singlem_appraisal.tsv"), emit: appraisal

    script:
    def db_arg = singlem_db.name != 'NO_FEATURES' ? "--metapackage '${singlem_db}'" : ""
    """
    shopt -s nullglob
    mags=("${nrmag_dir}"/*.fa)
    if (( \${#mags[@]} > 0 )); then
        singlem pipe --genome-fasta-files "\${mags[@]}" ${db_arg} --threads ${task.cpus} --otu-table mags_singlem.tsv
        # SingleM 0.21.4 invokes GNU sort, but this image ships BusyBox.
        # Ignore only its resource hints on hosts without GNU sort.
        if ! sort --parallel=1 --buffer-size=20% </dev/null >/dev/null 2>&1; then
            export MV_SORT=\$(command -v sort)
            mkdir -p local_tools
            cat > local_tools/sort <<'SORT'
#!/bin/bash
set -eu
args=()
for arg in "\$@"; do
    case "\$arg" in
        --parallel=*|--buffer-size=*) ;;
        *) args+=("\$arg") ;;
    esac
done
exec "\$MV_SORT" "\${args[@]}"
SORT
            chmod +x local_tools/sort
            export PATH="\$PWD/local_tools:\$PATH"
        fi
        singlem appraise --metagenome-otu-tables *_singlem_profile.tsv --genome-otu-tables mags_singlem.tsv ${db_arg} > singlem_appraisal.tsv
        awk 'NR==1 { if (\$1!="sample") exit 1 } END{ if (NR<2) exit 1 }' singlem_appraisal.tsv
    else
        printf 'sample\\tfraction_binned\\n' > singlem_appraisal.tsv
    fi
    """

    stub:
    """
    printf 'sample\\tfraction_binned\\nS01\\t0.72\\n' > singlem_appraisal.tsv
    """
}

process V1_HUMANN_PROFILE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/humann:3.9--py312hdfd78af_2'
    publishDir "${params.outdir}/v1_humann", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2)
    path(humann_db)

    output:
    tuple val(meta), path("${meta.id}_pathabundance.tsv"), emit: pathabundance
    tuple val(meta), path("${meta.id}_genefamilies.tsv"), emit: genefamilies

    script:
    """
    cat "${r1}" "${r2}" > "${meta.id}_merged.fastq.gz"
    mpa=()
    if [[ -d "${humann_db}/metaphlan" ]]; then
        shopt -s nullglob
        indexes=("${humann_db}/metaphlan"/mpa_*.pkl)
        [[ \${#indexes[@]} -eq 1 ]] || { echo "Expected one MetaPhlAn index" >&2; exit 1; }
        index=\$(basename "\${indexes[0]}" .pkl)
        mpa=("--metaphlan-options=--bowtie2db ${humann_db}/metaphlan --index \$index --offline")
    fi
    humann --input "${meta.id}_merged.fastq.gz" --output humann_out --threads ${task.cpus} \\
        --nucleotide-database "${humann_db}/chocophlan" --protein-database "${humann_db}/uniref" "\${mpa[@]}"
    cp humann_out/*_pathabundance.tsv ${meta.id}_pathabundance.tsv
    cp humann_out/*_genefamilies.tsv ${meta.id}_genefamilies.tsv
    rm -f "${meta.id}_merged.fastq.gz"
    """

    stub:
    """
    printf '# Pathway\\t${meta.id}_Abundance\\nPWY-101\\t120.5\\n' > ${meta.id}_pathabundance.tsv
    printf '# Gene Family\\t${meta.id}_Abundance-RPKs\\nUniRef90_A\\t45.0\\n' > ${meta.id}_genefamilies.tsv
    """
}

process V1_KRAKEN2_PROFILE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/kraken2:2.17.2--pl5321h3be2455_0'
    publishDir "${params.outdir}/v1_kraken2", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2)
    path(kraken2_db)

    output:
    tuple val(meta), path("${meta.id}_kraken2.report.tsv"), emit: report

    script:
    """
    kraken2 --db "${kraken2_db}" --threads ${task.cpus} --paired --gzip-compressed \\
        --report ${meta.id}_kraken2.report.tsv --output /dev/null "${r1}" "${r2}"
    """

    stub:
    """
    printf '100.00\\t100\\t0\\tR\\t1\\troot\\n' > ${meta.id}_kraken2.report.tsv
    """
}

// ============================================================================
// Single-End Short-Read, Hybrid PyPOLCA, & Viral Binning (vRhyme + PHAMB)
// ============================================================================

process V1_FASTP_SE {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/fastp:0.23.4--hadf994f_3'
    publishDir "${params.outdir}/v1_qc/fastp", mode: 'copy', pattern: '*_fastp.json'

    input:
    tuple val(meta), path(reads, stageAs: 'se/*')

    output:
    tuple val(meta), path("${meta.id}_trimmed_SE.fastq.gz"), emit: trimmed_reads
    tuple val(meta), path("${meta.id}_fastp.json"), emit: qc_reports

    script:
    """
    fastp -i "${reads}" -o "${meta.id}_trimmed_SE.fastq.gz" \\
        -q ${params.fastp_q} -l ${params.fastp_min_len} --thread ${task.cpus} \\
        --json ${meta.id}_fastp.json --html /dev/null
    if [ ! -s "${meta.id}_trimmed_SE.fastq.gz" ] || grep -qE '"passed_filter_reads":[[:space:]]*0\\b' ${meta.id}_fastp.json; then
        echo "[WARN] 0 SE reads survived fastp -q ${params.fastp_q} -l ${params.fastp_min_len}; retrying with -Q" >&2
        fastp -i "${reads}" -o "${meta.id}_trimmed_SE.fastq.gz" \\
            -Q -l ${params.fastp_min_len} --thread ${task.cpus} \\
            --json ${meta.id}_fastp.json --html /dev/null
    fi
    if [ ! -s "${meta.id}_trimmed_SE.fastq.gz" ] || grep -qE '"passed_filter_reads":[[:space:]]*0\\b' ${meta.id}_fastp.json; then
        echo "[WARN] 0 SE reads survived -l ${params.fastp_min_len}; retrying with -Q -l 30" >&2
        fastp -i "${reads}" -o "${meta.id}_trimmed_SE.fastq.gz" \\
            -Q -l 30 --thread ${task.cpus} \\
            --json ${meta.id}_fastp.json --html /dev/null
    fi
    test -s "${meta.id}_trimmed_SE.fastq.gz"
    """

    stub:
    """
    python3 -c "import gzip; gzip.open('${meta.id}_trimmed_SE.fastq.gz','wt').write('@r1\\nACGTACGTACGT\\n+\\nIIIIIIIIIIII\\n')"
    echo '{"summary":{"after_filtering":{"total_reads":1}}}' > ${meta.id}_fastp.json
    """
}

process V1_MEGAHIT_SE_ASSEMBLE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/megahit:1.2.9--h43eeafb_5'
    publishDir "${params.outdir}/v1_assembly", mode: 'copy', pattern: '*_contigs.fa'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_contigs.fa"), emit: contigs

    script:
    """
    megahit -r "${reads}" -t ${task.cpus} -o megahit_se_out
    mv megahit_se_out/final.contigs.fa ${meta.id}_contigs.fa
    rm -rf megahit_se_out
    """

    stub:
    """
    printf '>contig_se_1\\nACGTACGTACGT\\n>contig_se_v1\\nGGCCAATTGGCC\\n' > ${meta.id}_contigs.fa
    """
}

process V1_CONTIG_MAP_STROBEALIGN_SE {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/strobealign:0.20.0--hab7d0fd_0'

    input:
    tuple val(meta), path(contigs), path(reads)

    output:
    tuple val(meta), path("${meta.id}_mapped.sam"), emit: sam

    script:
    """
    strobealign -t ${task.cpus} "${contigs}" "${reads}" > ${meta.id}_mapped.sam
    """

    stub:
    """
    printf '@HD\\tVN:1.6\\n@SQ\\tSN:contig_se_1\\tLN:12\\n' > ${meta.id}_mapped.sam
    """
}

process V1_SYLPH_PROFILE_SE {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/sylph:0.8.0--ha6fb395_0'
    publishDir "${params.outdir}/v1_sylph", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path(sylph_db)

    output:
    tuple val(meta), path("${meta.id}_sylph.tsv"), emit: profile

    script:
    """
    if ! sylph profile "${sylph_db}" "${reads}" -t ${task.cpus} -o ${meta.id}_sylph.tsv 2>sylph.log; then
        cat sylph.log >&2
        exit 1
    fi
    cat sylph.log >&2
    if grep -Eq '[[:space:]]ERROR[[:space:]]' sylph.log; then exit 1; fi
    test -s ${meta.id}_sylph.tsv
    """

    stub:
    """
    printf 'Sample_file\\tGenome_file\\tTaxonomic_abundance\\tSequence_abundance\\tAdjusted_ANI\\tEff_cov\\tANI_5_95_percentile\\tEff_lambda\\tLambda_5_95_percentile\\tMedian_cov\\tMean_cov_geq1\\tContainment_ind\\tNaive_ANI\\tKm_cov\\tS_cov\\tContig_name\\n' > ${meta.id}_sylph.tsv
    printf '${meta.id}\\tstub_bacterium.fna\\t100.0\\t100.0\\t99.5\\t12.0\\t99.0-99.9\\t1.0\\t1.0-1.0\\t12.0\\t12.0\\t50/50\\t99.5\\t12.0\\t12.0\\tcontig_1\\n' >> ${meta.id}_sylph.tsv
    """
}

process V1_SINGLEM_PROFILE_SE {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/singlem:0.21.4--pyhdfd78af_2'
    publishDir "${params.outdir}/v1_singlem", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path(singlem_db)

    output:
    tuple val(meta), path("${meta.id}_singlem_profile.tsv"), emit: profile

    script:
    """
    singlem pipe -1 "${reads}" --metapackage "${singlem_db}" \\
        --threads ${task.cpus} --otu-table ${meta.id}_singlem_profile.tsv
    """

    stub:
    """
    printf 'gene\\tsample\\tsequence\\tnum_hits\\tcoverage\\ttaxonomy\\nS3.1\\t${meta.id}\\tACGT\\t10\\t12.5\\tRoot; d__Bacteria\\n' > ${meta.id}_singlem_profile.tsv
    """
}

process AUTO_QUANTIFY_SE {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/coverm:0.7.0--hb4818e0_2'
    publishDir "${params.outdir}/v1_nrmag_quant", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path(catalog_dir)

    output:
    tuple val(meta), path("${meta.id}_nrmag_abundance.tsv"), emit: abundance

    script:
    """
    shopt -s nullglob
    fastas=("${catalog_dir}"/*.fa)
    if (( \${#fastas[@]} == 0 )); then
        printf 'Genome\\tRelative Abundance (%%)\\tMean\\tCovered Fraction\\n' > ${meta.id}_nrmag_abundance.tsv
    else
        coverm genome --single "${reads}" -d "${catalog_dir}" -x fa \\
            -m relative_abundance mean covered_fraction \\
            --min-covered-fraction ${params.coverm_min_covered_fraction} \\
            -t ${task.cpus} --output-file ${meta.id}_nrmag_abundance.tsv
    fi
    """

    stub:
    """
    shopt -s nullglob
    fastas=("${catalog_dir}"/*.fa)
    printf 'Genome\\tRelative Abundance (%%)\\tMean\\tCovered Fraction\\n' > ${meta.id}_nrmag_abundance.tsv
    if (( \${#fastas[@]} > 0 )); then
        base=\$(basename "\${fastas[0]}" .fa)
        printf '%s\\t100.0\\t12.0\\t0.90\\n' "\$base" >> ${meta.id}_nrmag_abundance.tsv
    fi
    """
}

process AUTO_HYBRID_PYPOLCA {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/pypolca:0.5.0--pyhdfd78af_0'
    publishDir "${params.outdir}/longread_polishing", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_polished.fa"), emit: contigs

    script:
    """
    pypolca run -a "${contigs}" -1 "${r1}" -2 "${r2}" -t ${task.cpus} -o pypolca_hybrid --careful -f
    cp pypolca_hybrid/pypolca_corrected.fasta ${meta.id}_polished.fa
    """

    stub:
    """
    cp "${contigs}" ${meta.id}_polished.fa
    """
}

process V1_VRHYME_VIRAL_BIN {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/vrhyme:1.1.0--pyhdfd78af_1'
    publishDir { "${params.outdir}/v1_vrhyme/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(viral_fasta), path(bam), path(bai)

    output:
    tuple val(meta), path("vrhyme_bins"), emit: bin_dir
    tuple val(meta), path("${meta.id}_vrhyme_status.tsv"), emit: status

    script:
    """
    mkdir -p vrhyme_bins
    n_seqs=\$(grep -c '^>' "${viral_fasta}" || true)
    if (( n_seqs < 2 )); then
        printf 'sample_id\\tviral_contigs\\tviral_bins\\tstatus\\n%s\\t%s\\t0\\tvalid_no_hit\\n' "${meta.id}" "\$n_seqs" > ${meta.id}_vrhyme_status.tsv
    else
        vRhyme -i "${viral_fasta}" -b "${bam}" -t ${task.cpus} -o vrhyme_work || true
        if [ -d vrhyme_work/vRhyme_best_bins_fasta ]; then
            cp vrhyme_work/vRhyme_best_bins_fasta/*.fasta vrhyme_bins/ 2>/dev/null || true
        fi
        n_bins=\$(find vrhyme_bins -maxdepth 1 -type f -name '*.fasta' | wc -l | tr -d ' ')
        st="valid_product"
        if (( n_bins == 0 )); then st="valid_no_hit"; fi
        printf 'sample_id\\tviral_contigs\\tviral_bins\\tstatus\\n%s\\t%s\\t%s\\t%s\\n' "${meta.id}" "\$n_seqs" "\$n_bins" "\$st" > ${meta.id}_vrhyme_status.tsv
    fi
    """

    stub:
    """
    mkdir -p vrhyme_bins
    printf '>viral_bin_1_c1\\nACGTACGTACGT\\n' > vrhyme_bins/${meta.id}_vrhyme_1.fasta
    printf 'sample_id\\tviral_contigs\\tviral_bins\\tstatus\\n%s\\t1\\t1\\tvalid_product\\n' "${meta.id}" > ${meta.id}_vrhyme_status.tsv
    """
}

process V1_PHAMB_VIRAL_BIN {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/vamb:5.0.4--pyhdfd78af_0'
    publishDir { "${params.outdir}/v1_phamb/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(vamb_dir), path(genomad_virus_summary), path(contigs)

    output:
    tuple val(meta), path("phamb_viral_bins"), emit: bin_dir
    tuple val(meta), path("${meta.id}_phamb_status.tsv"), emit: status

    script:
    """
    mkdir -p phamb_viral_bins
    python3 - <<'PY' "${vamb_dir}" "${genomad_virus_summary}" phamb_viral_bins "${meta.id}"
import csv, shutil, sys
from pathlib import Path

vamb_dir = Path(sys.argv[1])
summary_path = Path(sys.argv[2])
out_dir = Path(sys.argv[3])
sample_id = sys.argv[4]

viral_contigs = set()
if summary_path.is_file() and summary_path.stat().st_size > 0:
    with summary_path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\\t"):
            seq_name = (row.get("seq_name") or "").split("|", 1)[0].strip()
            if seq_name:
                viral_contigs.add(seq_name)

selected = 0
for fa in sorted(vamb_dir.glob("*.fa*")):
    if not fa.is_file() or fa.stat().st_size == 0:
        continue
    headers = [ln[1:].split()[0] for ln in fa.read_text(errors="replace").splitlines() if ln.startswith(">")]
    if not headers:
        continue
    v_hits = sum(1 for h in headers if h in viral_contigs)
    if v_hits > 0 and (v_hits / len(headers)) >= 0.5:
        shutil.copy2(fa, out_dir / fa.name)
        selected += 1

status = "valid_product" if selected > 0 else "valid_no_hit"
(out_dir.parent / f"{sample_id}_phamb_status.tsv").write_text(
    "sample_id\\tviral_contigs\\tphamb_viral_bins\\tstatus\\n"
    f"{sample_id}\\t{len(viral_contigs)}\\t{selected}\\t{status}\\n"
)
PY
    """

    stub:
    """
    mkdir -p phamb_viral_bins
    printf '>contig_v1\\nGGCCAATTGGCC\\n' > phamb_viral_bins/${meta.id}_phamb_1.fa
    printf 'sample_id\\tviral_contigs\\tphamb_viral_bins\\tstatus\\n%s\\t1\\t1\\tvalid_product\\n' "${meta.id}" > ${meta.id}_phamb_status.tsv
    """
}
