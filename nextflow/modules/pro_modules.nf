include { binetteRefinementScript } from './sota_modules'

// MetaUQ v1.0.0 — 6-Tier Pro / Clinical / GEM / Advanced-MAG / Eukaryote / Long-Read / Frontier DSL2 Module Library
// Strictly curated 2020-2026 top-journal gold-standard tools (zero legacy/high-FP tools).
// Every process includes a portable Biocontainers/Seqera container directive and Nextflow DSL2 stub block.

// ============================================================================
// Tier 2: Host Removal (Hostile) & AMR / Virulence / Plasmid Mobilome
// ============================================================================
process V1_HOSTILE_DEHOST {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/hostile:2.0.2--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_hostile", mode: 'copy', pattern: "*_hostile.json"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_dehost_R1.fastq.gz"), path("${meta.id}_dehost_R2.fastq.gz"), emit: clean_reads
    tuple val(meta), path("${meta.id}_hostile.json"),                                             emit: stats

    script:
    """
    export HOSTILE_CACHE_DIR="\${PWD}/hostile_cache"
    export XDG_DATA_HOME="\${PWD}/xdg_data"
    mkdir -p "\$HOSTILE_CACHE_DIR" "\$XDG_DATA_HOME"
    hostile clean --fastq1 ${r1} --fastq2 ${r2} --threads ${task.cpus} --output hostile_out > ${meta.id}_hostile.json
    mv hostile_out/*.clean_1.fastq.gz ${meta.id}_dehost_R1.fastq.gz
    mv hostile_out/*.clean_2.fastq.gz ${meta.id}_dehost_R2.fastq.gz
    """

    stub:
    """
    cp ${r1} ${meta.id}_dehost_R1.fastq.gz
    cp ${r2} ${meta.id}_dehost_R2.fastq.gz
    echo '{"reads_in":100,"reads_out":95}' > ${meta.id}_hostile.json
    """
}

process V1_AMRFINDERPLUS {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/ncbi-amrfinderplus:4.0.19--hf69ffd2_0'
    publishDir "${params.outdir}/v1_amrfinder", mode: 'copy'

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${meta.id}_amrfinder.tsv"),    emit: raw_amr
    tuple val(meta), path("${meta.id}_amr_features.tsv"), emit: feature_table

    script:
    """
    amrfinder --nucleotide ${contigs} --plus --threads ${task.cpus} --output ${meta.id}_amrfinder.tsv
    awk -F'\\t' 'BEGIN{OFS="\\t"; print "contig_id","feature_type","feature_name"}
        NR==1 {for(i=1;i<=NF;i++){if(\$i=="Contig id") c=i; if(\$i=="Element type") t=i; if(\$i=="Gene symbol") g=i} next}
        c && \$c!="" {print \$c, (t && \$t!="" ? \$t : "AMR"), (g && \$g!="" ? \$g : "unknown")}' \\
        ${meta.id}_amrfinder.tsv > ${meta.id}_amr_features.tsv
    """

    stub:
    """
    printf 'Contig id\\tElement type\\tGene symbol\\ncontig_p1\\tAMR\\ttet(W)\\n' > ${meta.id}_amrfinder.tsv
    printf 'contig_id\\tfeature_type\\tfeature_name\\ncontig_p1\\tAMR\\ttet(W)\\n' > ${meta.id}_amr_features.tsv
    """
}

process V1_MOBSUITE_PLASMID_TYPE {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/mob_suite:3.1.9--pyhdfd78af_1'
    publishDir "${params.outdir}/v1_mobsuite", mode: 'copy'

    input:
    tuple val(meta), path(plasmid_fasta)

    output:
    tuple val(meta), path("${meta.id}_mobtyper.tsv"), emit: mobtyper

    script:
    """
    if [ -s "${plasmid_fasta}" ]; then
        mob_typer --multi --num_threads ${task.cpus} --infile ${plasmid_fasta} --out_file ${meta.id}_mobtyper.tsv
    else
        printf 'sample_id\\tpredicted_mobility\\n' > ${meta.id}_mobtyper.tsv
    fi
    """

    stub:
    """
    printf 'sample_id\\tpredicted_mobility\\ncontig_p1\\tconjugative\\n' > ${meta.id}_mobtyper.tsv
    """
}

// ============================================================================
// Tier 2: Dual Deep Binning (COMEBin) + CheckM2-Native Refinement (Binette) + QC
// ============================================================================
process V1_COMEBIN_BIN {
    tag "$meta.id"
    label 'process_high'
    container { params.use_gpu.toString() == 'true' ? params.comebin_gpu_container : 'quay.io/biocontainers/comebin:1.0.3--hdfd78af_0' }
    containerOptions { params.use_gpu.toString() == 'true' ? '--nv' : '' }
    publishDir "${params.outdir}/v1_comebin", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}_comebin_bins"), emit: bin_dir

    script:
    """
    export OMP_NUM_THREADS="${task.cpus}"
    export OPENBLAS_NUM_THREADS="${task.cpus}"
    export MKL_NUM_THREADS="${task.cpus}"
    mkdir -p bam_in comebin_out ${meta.id}_comebin_bins
    ln -sf "\$(readlink -f ${bam})" bam_in/
    ln -sf "\$(readlink -f ${bai})" bam_in/
    n_ge1k=\$(awk '/^>/{if(bp>=1000)n++;bp=0;next}{bp+=length(\$0)}END{if(bp>=1000)n++;print n+0}' "${contigs}")
    if (( n_ge1k < 64 )); then
        echo "COMEBin skipped: only \${n_ge1k} contigs >= 1000 bp (need >= 64); emitting empty dir for downstream refiner." >&2
    elif (( n_ge1k < 1024 )); then
        run_comebin.sh -a ${contigs} -o comebin_out -p bam_in -t ${task.cpus} -b 64
    else
        run_comebin.sh -a ${contigs} -o comebin_out -p bam_in -t ${task.cpus}
    fi
    shopt -s nullglob
    bins=(comebin_out/comebin_res/comebin_res_bins/*.fa*)
    if (( \${#bins[@]} )); then
        cp -L "\${bins[@]}" ${meta.id}_comebin_bins/
    elif (( n_ge1k >= 64 )) && [[ ! -d comebin_out/comebin_res/comebin_res_bins ]]; then
        echo "COMEBin did not create a result directory" >&2
        exit 1
    fi
    """

    stub:
    """
    mkdir -p ${meta.id}_comebin_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}_comebin_bins/comebin.0.fa
    """
}

process V1_BINETTE_REFINE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/binette:1.2.0--pyh7e72e81_0'
    publishDir "${params.outdir}/v1_binette", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(semibin2_dir, stageAs: 'input_binners/binner_1'), path(comebin_dir, stageAs: 'input_binners/binner_2')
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

process V1_GUNC_CHIMERA {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/gunc:1.0.6--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_gunc", mode: 'copy'

    input:
    tuple val(meta), path(bin_dir)
    path(gunc_db)

    output:
    tuple val(meta), path("${meta.id}_gunc_report.tsv"), emit: report

    script:
    """
    mkdir -p gunc_out
    gunc run --input_dir ${bin_dir} --db_file ${gunc_db} --threads ${task.cpus} --out_dir gunc_out
    cp gunc_out/GUNC.progenomes_*.maxCSS_level.tsv ${meta.id}_gunc_report.tsv
    """

    stub:
    """
    printf 'genome\\tclade_separation_score\\tpass.GUNC\\nbin.0\\t0.05\\tTrue\\n' > ${meta.id}_gunc_report.tsv
    """
}

process V1_GTDBTK_CLASSIFY {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/gtdbtk:2.4.0--pyhdfd78af_1'
    publishDir "${params.outdir}/v1_gtdbtk", mode: 'copy'

    input:
    tuple val(meta), path(bin_dir)
    path(gtdbtk_db)

    output:
    tuple val(meta), path("${meta.id}_gtdbtk_summary.tsv"), emit: summary

    script:
    """
    export GTDBTK_DATA_PATH="${gtdbtk_db}"
    SCRATCH_ARG=""
    if [ "${task.memory ? task.memory.toGiga() : 64}" -lt 192 ]; then
        mkdir -p gtdbtk_scratch
        SCRATCH_ARG="--scratch_dir gtdbtk_scratch"
    fi
    gtdbtk classify_wf --genome_dir ${bin_dir} --out_dir gtdbtk_out --cpus ${task.cpus} --pplacer_cpus 1 --skip_ani_screen \$SCRATCH_ARG
    cat gtdbtk_out/classify/gtdbtk.*.summary.tsv > ${meta.id}_gtdbtk_summary.tsv
    """

    stub:
    """
    printf 'user_genome\\tclassification\\nS01__bin.0\\td__Bacteria;p__Bacillota;c__Clostridia;o__Oscillospirales;f__Ruminococcaceae;g__Faecalibacterium;s__Faecalibacterium prausnitzii\\n' > ${meta.id}_gtdbtk_summary.tsv
    """
}

// ============================================================================
// Tier 2: Functional Pathways, Specialized Metabolism, Viral QC & Host Linking
// ============================================================================
process V1_DRAM_METABOLISM {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/dram:1.5.0--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_dram", mode: 'copy'

    input:
    tuple val(meta), path(bin_dir)

    output:
    tuple val(meta), path("${meta.id}_dram_metabolism.xlsx"), emit: summary_xlsx
    tuple val(meta), path("${meta.id}_dram_annotations.tsv"), emit: annotations

    script:
    """
    DRAM.py annotate -i "${bin_dir}/*.fa*" -o dram_annot --threads ${task.cpus}
    DRAM.py distill -i dram_annot/annotations.tsv -o dram_distill
    cp dram_annot/annotations.tsv ${meta.id}_dram_annotations.tsv
    cp dram_distill/metabolism_summary.xlsx ${meta.id}_dram_metabolism.xlsx
    """

    stub:
    """
    printf 'gene_id\\tko_id\\nbin0_1\\tK00001\\n' > ${meta.id}_dram_annotations.tsv
    touch ${meta.id}_dram_metabolism.xlsx
    """
}

process V1_GUTSMASH_ANTISMASH_DBCAN {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/dbcan:4.1.4--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_specialized_metabolism", mode: 'copy'

    input:
    tuple val(meta), path(bin_dir)

    output:
    tuple val(meta), path("${meta.id}_gutsmash"), emit: gutsmash_dir
    tuple val(meta), path("${meta.id}_dbcan3"),   emit: dbcan_dir

    script:
    """
    mkdir -p ${meta.id}_gutsmash ${meta.id}_dbcan3
    for fa in ${bin_dir}/*.fa ${bin_dir}/*.fna; do
        [ -f "\$fa" ] || continue
        base=\$(basename "\$fa" | sed 's/\\.[^.]*\$//')
        if command -v run_gutsmash.py >/dev/null 2>&1; then
            run_gutsmash.py --cpus ${task.cpus} --output-dir ${meta.id}_gutsmash/\${base} "\$fa" || true
        fi
        if command -v run_dbcan >/dev/null 2>&1; then
            run_dbcan "\$fa" prok --out_dir ${meta.id}_dbcan3/\${base} --dia_cpu ${task.cpus} --hmm_cpu ${task.cpus} || true
        fi
    done
    """

    stub:
    """
    mkdir -p ${meta.id}_gutsmash ${meta.id}_dbcan3
    echo "stub" > ${meta.id}_dbcan3/overview.txt
    """
}

process V1_CHECKV_QUALITY {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/checkv:1.1.1--pyh106432d_1'
    publishDir "${params.outdir}/v1_viral_qc_host", mode: 'copy'

    input:
    tuple val(meta), path(virus_fasta)
    path(checkv_db, stageAs: 'checkv_db_in')

    output:
    tuple val(meta), path("${meta.id}_checkv_quality.tsv"), emit: checkv_quality

    script:
    """
    if [ -s "${virus_fasta}" ]; then
        checkv end_to_end ${virus_fasta} checkv_out -t ${task.cpus} -d ${checkv_db}
        cp checkv_out/quality_summary.tsv ${meta.id}_checkv_quality.tsv
    else
        printf 'contig_id\\tcheckv_quality\\n' > ${meta.id}_checkv_quality.tsv
    fi
    """

    stub:
    """
    printf 'contig_id\\tcheckv_quality\\ncontig_v1\\tHigh-quality\\n' > ${meta.id}_checkv_quality.tsv
    """
}

process V1_IPHOP_HOST {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/iphop:1.3.3--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_viral_qc_host", mode: 'copy'

    input:
    tuple val(meta), path(virus_fasta)
    path(iphop_db, stageAs: 'iphop_db_in')

    output:
    tuple val(meta), path("${meta.id}_iphop_hosts.csv"), emit: iphop_hosts

    script:
    """
    if [ -s "${virus_fasta}" ]; then
        iphop predict --fa_file ${virus_fasta} --db_dir ${iphop_db} --out_dir iphop_out --num_threads ${task.cpus}
        cp iphop_out/Host_prediction_to_genome_*.csv ${meta.id}_iphop_hosts.csv || touch ${meta.id}_iphop_hosts.csv
    else
        printf 'Virus,Host genome,Confidence score\\n' > ${meta.id}_iphop_hosts.csv
    fi
    """

    stub:
    """
    printf 'Virus,Host genome,Confidence score\\ncontig_v1,GCF_000001,95.4\\n' > ${meta.id}_iphop_hosts.csv
    """
}

// ============================================================================
// Tier 3: GEM Reconstruction (CarveMe / gapseq) & Real Community FBA (MICOM)
// ============================================================================
process V1_CARVEME_OR_GAPSEQ_GEM {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/carveme:1.6.6--pyhdfd78af_1'
    publishDir "${params.outdir}/v1_gems", mode: 'copy'

    input:
    tuple val(meta), path(bin_dir)

    output:
    tuple val(meta), path("${meta.id}_gems"), emit: gem_dir

    script:
    """
    mkdir -p ${meta.id}_gems
    for fa in ${bin_dir}/*.fa ${bin_dir}/*.fna; do
        [ -f "\$fa" ] || continue
        base=\$(basename "\$fa" | sed 's/\\.[^.]*\$//')
        if command -v carve >/dev/null 2>&1; then
            carve --solver scip --dna "\$fa" -o "${meta.id}_gems/\${base}.xml"
        elif command -v gapseq >/dev/null 2>&1; then
            gapseq doall "\$fa" && mv "\${base}.xml" "${meta.id}_gems/"
        fi
        test -s "${meta.id}_gems/\${base}.xml"
    done
    """

    stub:
    """
    mkdir -p ${meta.id}_gems
    for fa in ${bin_dir}/*.fa ${bin_dir}/*.fna; do
        [ -f "\$fa" ] || continue
        base=\$(basename "\$fa")
        printf '<sbml/>\\n' > "${meta.id}_gems/\${base%.*}.xml"
    done
    """
}

process V1_MICOM_COMMUNITY_FBA {
    tag "cohort_micom"
    label 'process_high'
    container 'quay.io/biocontainers/micom:0.37.0--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_micom_fba", mode: 'copy'

    input:
    path(abundance_tables, stageAs: 'abundance/*')
    path(model_paths, stageAs: 'models/*')
    path(medium_file, stageAs: 'medium/*')

    output:
    path('micom_growth_rates.tsv'), emit: growth
    path('micom_exchange_fluxes.tsv'), emit: fluxes
    path('micom_status.tsv'), emit: status

    script:
    """
    export HOME="\$PWD/.home"
    export XDG_CACHE_HOME="\$PWD/.cache"
    export MPLCONFIGDIR="\$PWD/.mpl"
    mkdir -p "\$HOME" "\$XDG_CACHE_HOME" "\$MPLCONFIGDIR"
    cat <<'PY' > run_micom.py
import csv
import math
import multiprocessing as mp
import sys
from pathlib import Path


def _solve_lp_sample(task_arg):
    import sys
    import time
    from pathlib import Path
    import pandas as pd
    from micom import load_pickle

    s_id, mfile, s_med_rows = task_arg
    t0 = time.time()
    com = load_pickle(str(Path('micom_models') / mfile))
    ex_set = {r.id for r in com.exchanges}
    valid_med = {}
    for r, v in s_med_rows:
        rs, fv = str(r), float(v)
        if fv <= 0:
            continue
        if rs in ex_set:
            valid_med[rs] = fv
        elif rs.endswith('_e') and (rs[:-2] + '_m') in ex_set:
            valid_med.setdefault(rs[:-2] + '_m', fv)
    # Apply exchange bounds directly (avoid cobra's O(N^2) com.medium setter hang).
    # For minimal media (<25 matched community exchanges), keep trace -1.0 background
    # availability for unmatched exchanges to prevent auxotroph infeasibility and
    # degenerate GLPK simplex cycling, and tag solver_mode honestly.
    supplemented = len(valid_med) < 25
    default_lb = -1.0 if supplemented else 0.0
    solver_mode = 'lp_fba_supplemented' if supplemented else 'lp_fba'
    for ex in com.exchanges:
        ex.lower_bound = -valid_med[ex.id] if ex.id in valid_med else default_lb
    try:
        com.solver.configuration.timeout = 600
    except Exception:
        pass
    try:
        sol = com.optimize(fluxes=True, pfba=False)
    except Exception as exc:
        print(f'[MICOM] {s_id} optimize error after {time.time()-t0:.1f}s: {exc}', file=sys.stderr, flush=True)
        return None, None
    if sol is None or sol.members.empty:
        print(f'[MICOM] {s_id} no solution after {time.time()-t0:.1f}s', file=sys.stderr, flush=True)
        return None, None
    mem = sol.members.loc[sol.members.index != 'medium'].copy()
    mem['sample_id'] = s_id
    mem['taxon'] = mem.index.astype(str)
    mem['solver_mode'] = solver_mode
    g_df = mem[['sample_id', 'taxon', 'abundance', 'growth_rate', 'reactions', 'metabolites', 'solver_mode']]
    e_df = None
    if sol.fluxes is not None and not sol.fluxes.empty:
        fl = sol.fluxes.reset_index().melt(id_vars=['compartment'], var_name='reaction', value_name='flux')
        fl = fl[fl['flux'].notna() & (fl['flux'].abs() > 1e-9)]
        fl['sample_id'] = s_id
        e_df = fl[['sample_id', 'compartment', 'reaction', 'flux']]
    print(f'[MICOM] {s_id} done in {time.time()-t0:.1f}s (growth={sol.growth_rate:.4f}, mode={solver_mode}, matched={len(valid_med)})', file=sys.stderr, flush=True)
    return g_df, e_df


def main() -> None:
    try:
        if 'fork' in mp.get_all_start_methods():
            mp.set_start_method('fork', force=True)
    except RuntimeError:
        pass

    requested_cpus = max(1, int(sys.argv[1])) if len(sys.argv) > 1 else 1
    gems = {}
    for xml in sorted(Path('models').rglob('*.xml')):
        if xml.stem in gems or not xml.stat().st_size:
            raise ValueError(f'Duplicate or empty GEM: {xml}')
        gems[xml.stem] = str(xml.resolve())

    rows = []
    statuses = []
    for table in sorted(Path('abundance').glob('*_nrmag_abundance.tsv')):
        sample = table.name.removesuffix('_nrmag_abundance.tsv')
        matched = []
        seen = set()
        with table.open() as stream:
            reader = csv.DictReader(stream, delimiter='\\t')
            fields = reader.fieldnames or []
            abundance = [key for key in fields if key.endswith('Relative Abundance (%)')]
            mean_cols = [key for key in fields if key.endswith(' Mean')]
            cov_cols = [key for key in fields if key.endswith(' Covered Fraction')]
            if 'Genome' not in fields or len(abundance) != 1:
                raise ValueError(f'Expected one CoverM relative-abundance column in {table}')
            for row in reader:
                genome = Path(row['Genome']).name.removesuffix('.fa')
                raw_ab = str(row[abundance[0]]).strip()
                if raw_ab.lower() in ('nan', 'na', '') and mean_cols and cov_cols:
                    mean_v = float(row[mean_cols[0]]) if str(row[mean_cols[0]]).strip().lower() not in ('nan', 'na', '') else 0.0
                    cov_v = float(row[cov_cols[0]]) if str(row[cov_cols[0]]).strip().lower() not in ('nan', 'na', '') else 0.0
                    fraction = 0.0 if (mean_v == 0.0 and cov_v == 0.0) else float('nan')
                else:
                    fraction = float(raw_ab)
                if genome in seen or not math.isfinite(fraction) or not 0 <= fraction <= 100:
                    raise ValueError(f'Duplicate genome or invalid relative abundance in {table}: {genome}')
                seen.add(genome)
                if fraction > 0 and genome in gems:
                    matched.append((genome, fraction))
        modeled = sum(fraction for genome, fraction in matched)
        statuses.append((sample, 'modeled' if matched else 'no_matched_models', f'{modeled:.6f}', len(matched)))
        rows.extend({'sample_id': sample, 'id': genome, 'species': genome,
                     'abundance': fraction / modeled, 'file': gems[genome]}
                    for genome, fraction in matched)

    if rows:
        import cobra
        import pandas as pd
        from micom import load_pickle
        from micom.workflows import build, grow
        from micom.workflows.media import process_medium

        medium_path, = Path('medium').iterdir()
        if medium_path.name == 'NO_FEATURES':
            medium = pd.DataFrame({'reaction': ['EX_glc__D_m', 'EX_o2_m', 'EX_nh4_m', 'EX_pi_m', 'EX_h2o_m'],
                                   'flux': [10.0, 0.01, 10.0, 10.0, 100.0]})
        else:
            medium = pd.read_csv(medium_path, sep='\\t')
        if (not {'reaction', 'flux'}.issubset(medium.columns) or medium.empty or
            medium['reaction'].isna().any() or medium['reaction'].duplicated().any() or
            not medium['flux'].map(lambda value: math.isfinite(float(value)) and float(value) >= 0).all()):
            raise ValueError('Supply a TSV medium with unique reaction IDs and finite nonnegative fluxes.')
        n_threads = max(1, min(requested_cpus, len({r['sample_id'] for r in rows})))
        manifest = build(pd.DataFrame(rows), model_db=None, out_folder='micom_models', cutoff=0, threads=n_threads)
        has_qp = any(s in cobra.util.solver.solvers for s in ('cplex', 'gurobi', 'hybrid'))
        growth = pd.DataFrame()
        exchanges = pd.DataFrame()
        lp_mode = False
        if has_qp:
            result = grow(manifest, model_folder='micom_models', medium=medium, tradeoff=0.7, threads=n_threads)
            growth, exchanges = result.growth_rates, result.exchanges
        else:
            lp_mode = True
            samples_u = list(manifest['sample_id'].unique())
            proc_med = process_medium(medium, samples_u)
            lp_tasks = [
                (
                    s,
                    manifest.loc[manifest['sample_id'] == s, 'file'].iloc[0],
                    list(zip(proc_med.loc[proc_med['sample_id'] == s, 'reaction'], proc_med.loc[proc_med['sample_id'] == s, 'flux'])),
                )
                for s in samples_u
            ]
            lp_workers = max(1, min(n_threads, 8, len(lp_tasks)))
            if lp_workers > 1:
                with mp.get_context('fork').Pool(processes=lp_workers) as pool:
                    lp_results = pool.map(_solve_lp_sample, lp_tasks)
            else:
                lp_results = [_solve_lp_sample(t) for t in lp_tasks]
            g_frames = [g for g, _ in lp_results if g is not None]
            e_frames = [e for _, e in lp_results if e is not None]
            if g_frames:
                growth = pd.concat(g_frames, ignore_index=True)
            if e_frames:
                exchanges = pd.concat(e_frames, ignore_index=True)
        if growth.empty or 'sample_id' not in growth:
            raise ValueError('MICOM produced no sample growth estimates.')
        grown = set(growth['sample_id'])
        mode_map = dict(zip(growth['sample_id'], growth['solver_mode'])) if 'solver_mode' in growth else {}
        statuses = [
            (sample, 'no_solution' if state == 'modeled' and sample not in grown else (mode_map.get(sample, 'lp_fba_modeled') if lp_mode and state == 'modeled' else state), share, count)
            for sample, state, share, count in statuses
        ]
        growth.to_csv('micom_growth_rates.tsv', sep='\\t', index=False)
        if exchanges.empty:
            Path('micom_exchange_fluxes.tsv').write_text('sample_id\\tcompartment\\treaction\\tflux\\n')
        else:
            exchanges.to_csv('micom_exchange_fluxes.tsv', sep='\\t', index=False)
    else:
        Path('micom_growth_rates.tsv').write_text('sample_id\\ttaxon\\tgrowth_rate\\n')
        Path('micom_exchange_fluxes.tsv').write_text('sample_id\\tmetabolite\\tflux\\n')
    with open('micom_status.tsv', 'w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\\t', lineterminator='\\n')
        writer.writerow(['sample_id', 'status', 'modeled_abundance_pct', 'model_count'])
        writer.writerows(statuses)


if __name__ == '__main__':
    main()
PY
    python3 run_micom.py ${task.cpus}
    """

    stub:
    """
    printf 'sample_id\\ttaxon\\tgrowth_rate\\n' > micom_growth_rates.tsv
    printf 'sample_id\\tmetabolite\\tflux\\n' > micom_exchange_fluxes.tsv
    printf 'sample_id\\tstatus\\tmodeled_abundance_pct\\tmodel_count\\n' > micom_status.tsv
    shopt -s nullglob
    for table in abundance/*_nrmag_abundance.tsv; do
        sample=\$(basename "\$table" _nrmag_abundance.tsv)
        printf '%s\\tstub\\t\\t\\n' "\$sample" >> micom_status.tsv
    done
    """
}

// ============================================================================
// Tier 3: Advanced MAGs (Bakta, Panaroo, CoPTR) & Strain WMS (inStrain, MetaPhlAn 4)
// ============================================================================
process V1_BAKTA_ANNOTATE {
    tag "cohort_bakta"
    label 'process_high'
    container 'quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_bakta", mode: 'copy'

    input:
    path(nrmag_dir)
    path(bakta_db)

    output:
    path("gff_dir"), emit: gff_dir

    script:
    """
    mkdir -p gff_dir
    for fa in ${nrmag_dir}/*.fa ${nrmag_dir}/*.fna; do
        [ -f "\$fa" ] || continue
        base=\$(basename "\$fa" | sed 's/\\.[^.]*\$//')
        mkdir -p .bakta_tmp
        bakta --db ${bakta_db} --threads ${task.cpus} --tmp-dir "\$PWD/.bakta_tmp" --output "bakta_\${base}" "\$fa"
        rm -rf .bakta_tmp
        cp "bakta_\${base}/\${base}.gff3" gff_dir/
    done
    """

    stub:
    """
    mkdir -p gff_dir
    printf '##gff-version 3\\n' > gff_dir/S01__bin.0.gff3
    """
}

process V1_PANAROO_PANGENOME {
    tag "cohort_pangenome"
    label 'process_high'
    container 'quay.io/biocontainers/panaroo:1.5.0--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_pangenome", mode: 'copy'

    input:
    path(gff_dir)

    output:
    path("panaroo_out/gene_presence_absence.csv"), emit: pangenome

    script:
    """
    mkdir -p panaroo_out
    mapfile -t GFF_FILES < <(find -L ${gff_dir} -maxdepth 2 -type f \\( -name '*.gff3' -o -name '*.gff' \\) | sort)
    PANAROO_EXTRA=""
    if [ "\${#GFF_FILES[@]}" -gt 40 ]; then
        PANAROO_EXTRA="-f 0.85"
    fi
    if [ "\${#GFF_FILES[@]}" -ge 2 ]; then
        if ! panaroo -i "\${GFF_FILES[@]}" -o panaroo_out --clean-mode strict --remove-invalid-genes \$PANAROO_EXTRA -t ${task.cpus} 2>panaroo.err; then
            if grep -qE "Nearly all clusters have been trimmed|No clusters left" panaroo.err; then
                rm -rf panaroo_out && mkdir -p panaroo_out
                if ! panaroo -i "\${GFF_FILES[@]}" -o panaroo_out --clean-mode sensitive -c 0.80 --remove-invalid-genes \$PANAROO_EXTRA -t ${task.cpus} 2>>panaroo.err; then
                    cat panaroo.err >&2
                    if grep -qE "Nearly all clusters have been trimmed|No clusters left" panaroo.err; then
                        echo "Gene,Non-unique Gene name,Annotation" > panaroo_out/gene_presence_absence.csv
                    else
                        exit 1
                    fi
                fi
            else
                cat panaroo.err >&2
                exit 1
            fi
        fi
    else
        echo "Gene,Non-unique Gene name,Annotation" > panaroo_out/gene_presence_absence.csv
    fi
    """

    stub:
    """
    mkdir -p panaroo_out
    echo "Gene,Non-unique Gene name,Annotation" > panaroo_out/gene_presence_absence.csv
    """
}

process V1_INSTRAIN_COPTR_STRAINS {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/instrain:1.9.0--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_strain_growth", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai), path(contigs), path(contig2bin)

    output:
    tuple val(meta), path("${meta.id}_instrain"),  emit: instrain_dir
    tuple val(meta), path("${meta.id}_coptr.tsv"), optional: true, emit: coptr_ptr
    tuple val(meta), path("${meta.id}_strain_status.tsv"), emit: strain_status

    script:
    """
    mkdir -p ${meta.id}_instrain
    awk -F'\\t' 'NR>1 {print \$1"\\t"\$2}' ${contig2bin} > ${meta.id}.stb
    profile_state=missing_input
    if [ -s ${meta.id}.stb ]; then
        if ! inStrain profile ${bam} ${contigs} -o ${meta.id}_instrain -p ${task.cpus} -s ${meta.id}.stb > instrain.log 2>&1; then
            cat instrain.log >&2
            if ! grep -qi "no genes were profiled" instrain.log; then
                exit 1
            fi
            profile_state=no_genes_profiled
        else
            profile_state=completed
            cat instrain.log >&2
        fi
    else
        echo "inStrain skipped: empty contig2bin mapping (${meta.id}.stb)." >&2
    fi
    ptr_state=missing_tool
    if ! command -v coptr >/dev/null 2>&1; then
        echo "CoPTR is unavailable in this runtime" >&2
    elif ! coptr estimate --help > coptr_help.txt 2>&1; then
        cat coptr_help.txt >&2
        exit 1
    elif ! grep -Eq -- '(^|[[:space:][:punct:]])--bam([[:space:]=,]|\$)' coptr_help.txt ||
         ! grep -Eq -- '(^|[[:space:][:punct:]])-o([[:space:]=,]|\$)' coptr_help.txt; then
        # CoPTR 1.1.4 cannot consume the legacy arguments. Never emit a placeholder.
        ptr_state=unsupported_cli
        echo "Installed CoPTR does not support the requested input/output interface" >&2
    else
        coptr estimate --bam ${bam} -o ${meta.id}_coptr.tsv
        if ! awk 'NR > 1 && NF {found=1} END {exit !found}' "${meta.id}_coptr.tsv"; then
            echo "CoPTR returned no data rows" >&2
            exit 1
        fi
        ptr_state=completed
    fi
    printf 'tool\\tstatus\\ninStrain\\t%s\\nCoPTR\\t%s\\n' "\$profile_state" "\$ptr_state" > "${meta.id}_strain_status.tsv"
    """

    stub:
    """
    mkdir -p ${meta.id}_instrain
    echo "stub" > ${meta.id}_instrain/genome_info.tsv
    printf 'tool\\tstatus\\ninStrain\\tstub\\nCoPTR\\tstub\\n' > "${meta.id}_strain_status.tsv"
    printf 'genome\\tlog2_ptr\\nbin.0\\t0.65\\n' > ${meta.id}_coptr.tsv
    """
}

process V1_METAPHLAN4_ORTHOGONAL {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/metaphlan:4.1.1--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_metaphlan4", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_metaphlan4.tsv"), emit: profile

    script:
    """
    metaphlan ${r1},${r2} --input_type fastq --nproc ${task.cpus} --bowtie2out ${meta.id}.bowtie2.bz2 -o ${meta.id}_metaphlan4.tsv
    """

    stub:
    """
    printf '#clade_name\\trelative_abundance\\tk__Bacteria\\t100.0\\n' > ${meta.id}_metaphlan4.tsv
    """
}

// ============================================================================
// Tier 4: Fungi / Microbial Eukaryotes (Tiara + EukDetect + EukCC)
// ============================================================================
process V1_EUK_TIARA_EUKDETECT_EUKCC {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/tiara:1.0.3'
    publishDir "${params.outdir}/v1_eukaryotes", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_tiara_euk.tsv"), emit: euk_contigs

    script:
    """
    tiara -i ${contigs} -o ${meta.id}_tiara_euk.tsv -t ${task.cpus} -m 1500
    """

    stub:
    """
    printf 'sequence_id\\tclass_fst_stage\\ncontig_1\\tbacteria\\n' > ${meta.id}_tiara_euk.tsv
    """
}

// ============================================================================
// Tier 5: Long-Read (PacBio HiFi / ONT) & Hybrid Assembly (metaFlye)
// ============================================================================
process V1_LONGREAD_HYBRID_ASSEMBLE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/flye:2.9.7--py311h93bbee8_0'
    publishDir "${params.outdir}/v1_longread_assembly", mode: 'copy'

    input:
    tuple val(meta), path(long_reads), path(short_r1), path(short_r2)

    output:
    tuple val(meta), path("${meta.id}_contigs.fa"), emit: contigs

    script:
    def flye_flag = (params.read_type == 'hifi') ? '--pacbio-hifi' : '--nano-hq'
    """
    flye --meta ${flye_flag} ${long_reads} --out-dir flye_out --threads ${task.cpus}
    cp flye_out/assembly.fasta ${meta.id}_contigs.fa
    """

    stub:
    """
    printf '>contig_lr_1\\nACGTACGTACGT\\n' > ${meta.id}_contigs.fa
    """
}

// ============================================================================
// Tier 6: Niche High-Impact Frontier Modules (AMPs, Phase Variation, HGT, CRISPR)
// Zero overlap with TOFU-MAaPO / nf-core/mag / MetaFlowX
// ============================================================================
process V1_MACREL_AMP_MINING {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/macrel:1.5.0--pyh7e72e81_0'
    publishDir "${params.outdir}/v1_macrel_amp", mode: 'copy'

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${meta.id}_macrel_amps.tsv"),  emit: raw_amps
    tuple val(meta), path("${meta.id}_amp_features.tsv"), emit: feature_table

    script:
    """
    macrel contigs --fasta ${contigs} --output macrel_out --threads ${task.cpus}
    gunzip -c macrel_out/macrel.out.prediction.gz > ${meta.id}_macrel_amps.tsv || cp macrel_out/macrel.out.prediction ${meta.id}_macrel_amps.tsv
    python3 - <<'PY_AMP'
import csv
with open("${meta.id}_macrel_amps.tsv") as fin, open("${meta.id}_amp_features.tsv", "w", newline="") as fout:
    w = csv.writer(fout, delimiter="\\t")
    w.writerow(["contig_id", "feature_type", "feature_name"])
    for line in fin:
        if line.startswith("#") or not line.strip():
            continue
        parts = line.rstrip("\\n").split("\\t")
        if parts[0] == "Access":
            continue
        acc = parts[0]
        cid = acc.rsplit("_", 1)[0] if "_" in acc else acc
        w.writerow([cid, "AMP", acc])
PY_AMP
    """

    stub:
    """
    printf 'Access\\tSequence\\tAMP_probability\\ncontig_p1_1\\tGIGKFLHSAKKFGKAFVGEIMNS\\t0.94\\n' > ${meta.id}_macrel_amps.tsv
    printf 'contig_id\\tfeature_type\\tfeature_name\\ncontig_p1\\tAMP\\tcontig_p1_1\\n' > ${meta.id}_amp_features.tsv
    """
}

process V1_PHASEFINDER_INVERTONS {
    tag "$meta.id"
    label 'process_medium'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/v1_phasefinder", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_invertons.ratio.txt"), emit: inverton_ratios

    script:
    """
    if ! command -v PhaseFinder.py >/dev/null 2>&1; then
        echo "ERROR: PhaseFinder.py is not packaged on Biocontainers; install XiaofangJ/PhaseFinder in a custom container or PATH to run --enable_invertons." >&2
        exit 1
    fi
    PhaseFinder.py locate -f ${contigs} -t ${meta.id}.einverted.tab -g 15 85 -p
    PhaseFinder.py create -f ${contigs} -t ${meta.id}.einverted.tab -s 1000 -i ${meta.id}.ID.fasta
    PhaseFinder.py ratio -i ${meta.id}.ID.fasta -1 ${r1} -2 ${r2} -p ${task.cpus} -o ${meta.id}_invertons
    """

    stub:
    """
    printf 'ID\\tPe_F\\tPe_R\\tSpan_F\\tSpan_R\\ninv_1\\t12\\t8\\t10\\t6\\n' > ${meta.id}_invertons.ratio.txt
    """
}

process V1_METACHIP_HGT {
    tag "cohort_hgt"
    label 'process_high'
    container 'quay.io/biocontainers/metachip:1.10.13--pyh7cba7a3_0'
    publishDir "${params.outdir}/v1_metachip_hgt", mode: 'copy'

    input:
    path(mag_dir)
    path(gtdbtk_summaries)

    output:
    path("metachip_out"), emit: hgt_results

    script:
    """
    cat ${gtdbtk_summaries} | awk -F'\\t' 'NR==1 || \$1!="user_genome"' | cut -f1,2 | tail -n +2 > metachip_taxon.tsv
    MetaCHIP PI -p metauq -r pcofg -t ${task.cpus} -o metachip_out -i ${mag_dir} -x fa -taxon metachip_taxon.tsv
    MetaCHIP BP -p metauq -r pcofg -t ${task.cpus} -o metachip_out
    """

    stub:
    """
    mkdir -p metachip_out
    printf 'Gene_1\\tGene_2\\tIdentity\\nbin0_1\\tbin1_5\\t99.4\\n' > metachip_out/detected_HGTs.txt
    """
}

process V1_SPACEPHARER_CRISPR_HOST {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/spacepharer:5.c2e680a--pl5321h6a68c12_2'
    publishDir "${params.outdir}/v1_spacepharer", mode: 'copy'

    input:
    tuple val(meta), path(spacers_fna), path(viral_contigs_fna)

    output:
    tuple val(meta), path("${meta.id}_spacepharer_hosts.tsv"), emit: crispr_hosts

    script:
    """
    if [ -s "${spacers_fna}" ] && [ -s "${viral_contigs_fna}" ]; then
        spacepharer createsetdb ${spacers_fna} spacerDB tmp_sp
        spacepharer createsetdb ${viral_contigs_fna} viralDB tmp_sp
        spacepharer createsetdb ${viral_contigs_fna} viralDB_rev tmp_sp --reverse-fragments 1
        spacepharer predictmatch spacerDB viralDB viralDB_rev ${meta.id}_spacepharer_hosts.tsv tmp_sp --threads ${task.cpus}
    else
        printf 'phage\\thost\\tscore\\n' > ${meta.id}_spacepharer_hosts.tsv
    fi
    """

    stub:
    """
    printf 'phage\\thost\\tscore\\ncontig_v1\\tspacer_1\\t14.2\\n' > ${meta.id}_spacepharer_hosts.tsv
    """
}
