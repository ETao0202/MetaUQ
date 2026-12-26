nextflow.enable.dsl = 2

// Includes capture params at load time. A standalone launch does not load
// the checkout's root nextflow.config, so declare these before either include.
params.fixture_dir = '.'
params.outdir = './mapping_results'
params.osc_envs_root = null
params.metauq_container = 'metauq:local'
params.save_sra_reads = false
params.save_clean_reads = false
params.prune_min_ani = 95.0
params.prune_min_eff_cov = 0.25
params.prune_min_containment_frac = 0.15
params.prune_max_reassigned_frac = 0.50

include { V1_SYLPH_PROFILE; V1_PRUNED_COMPETITIVE_MAP } from '../../nextflow/workflows/v1_reference_stack'
include { METAUQ_PRUNE_DECOYS; METAUQ_COMPARE_REFERENCES; METAUQ_VERIFY_REFERENCE_MAP } from '../../nextflow/modules/metauq/metauq_modules'

workflow {
    def root = file(params.fixture_dir, checkIfExists: true)
    // Match the synthetic catalogue's sketch density (sylph sketch -c 5).
    def meta = [id: 'demo', sylph_c: 5]
    def version = 'random_dna_patch_fixture_v1'
    def r1 = file(root.resolve('demo_R1.fastq'), checkIfExists: true)
    def r2 = file(root.resolve('demo_R2.fastq'), checkIfExists: true)
    def candidates = file(root.resolve('candidates.txt'), checkIfExists: true)
    V1_SYLPH_PROFILE(Channel.of(tuple(meta, r1, r2)), file(root.resolve('fixture.syldb'), checkIfExists: true), version)
    METAUQ_PRUNE_DECOYS(V1_SYLPH_PROFILE.out.profile.map { m, p -> tuple(m, p, candidates) })
    arms = METAUQ_PRUNE_DECOYS.out.pruned_table.flatMap { m, pruning ->
        ['full', 'pruned'].collect { arm -> tuple(m, r1, r2, pruning, arm) }
    }
    V1_PRUNED_COMPETITIVE_MAP(arms, file(root.resolve('refs'), checkIfExists: true), version)
    METAUQ_VERIFY_REFERENCE_MAP(V1_PRUNED_COMPETITIVE_MAP.out.abundance, version)
    full = V1_PRUNED_COMPETITIVE_MAP.out.abundance
        .filter { m, arm, p, sources -> arm == 'full' }.map { m, arm, p, sources -> tuple(m, p) }
    pruned = V1_PRUNED_COMPETITIVE_MAP.out.abundance
        .filter { m, arm, p, sources -> arm == 'pruned' }.map { m, arm, p, sources -> tuple(m, p) }
    pairs = full.join(pruned, failOnMismatch: true, failOnDuplicate: true)
        .join(METAUQ_PRUNE_DECOYS.out.pruned_table, failOnMismatch: true, failOnDuplicate: true)
    METAUQ_COMPARE_REFERENCES(pairs, file(root.resolve('truth.tsv'), checkIfExists: true), version)
}
