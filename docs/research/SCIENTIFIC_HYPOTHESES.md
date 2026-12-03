# MetaUQ Phase 0: Scientific Hypotheses & Mathematical Specification (V3-Fixed)

All mathematical specifications below incorporate the V3 red-team fixes. No unverified claims of optimality or complete bias elimination are permitted.

## 1. MetaRecBias: Stage-Resolved Genome & Functional Recovery Bias

### 1.1 Core Scientific Hypothesis
In short-read genome-resolved metagenomics, gene and functional region recovery is systematically non-uniform across replicon types (chromosome core, chromosome accessory, genomic island, prophage, plasmid), repeat structure, strain-sharing, and coverage. Global MAG completeness (e.g., CheckM2) systematically miscalibrates gene- and region-specific recovery probability and fails to account for genomes that are not recovered as MAGs at all.

### 1.2 Stage-Specific Decomposition (Including Unrecovered Genomes)
For a true genome $g$ present in community $m$ and a gene/region $k \in g$, define binary recovery indicators along the full pipeline:
$$\text{Truth} \xrightarrow{R_{mg}} \text{Reads} \xrightarrow{A_{mgk}} \text{Assembly} \xrightarrow{B_{mgk}} \text{Binning/Refinement} \xrightarrow{H_{mgk}} \text{Correct Host MAG} \xrightarrow{F_{mgk}} \text{Functional Annotation}$$

Crucially, we explicitly model **unconditional genome-to-MAG recovery** $M_{mg} \in \{0,1\}$ (whether genome $g$ is recovered as a MAG passing quality criteria at all), rather than conditioning solely on recovered MAGs:
- **Genome recovery probability:** $P(M_{mg} = 1 \mid \mathbf{x}_{mg}^{\text{sample}})$
- **Assembly recovery probability:** $P(A_{mgk} = 1 \mid \mathbf{x}_{mgk})$
- **Binning assignment probability (conditional on assembly):** $P(B_{mgk} = 1 \mid A_{mgk} = 1, \mathbf{x}_{mgk})$
- **Correct host assignment probability:** $P(H_{mgk} = 1 \mid B_{mgk} = 1, \mathbf{x}_{mgk})$
- **Functional annotation probability (conditional on binned sequence):** $P(F_{mgk} = 1 \mid H_{mgk} = 1, \mathbf{x}_{mgk})$
- **Overall gene detection probability in a correctly assigned MAG:**
  $$P(D_{mgk} = 1) = P(A_{mgk}=1) \cdot P(B_{mgk}=1 \mid A_{mgk}=1) \cdot P(H_{mgk}=1 \mid B_{mgk}=1) \cdot P(F_{mgk}=1 \mid H_{mgk}=1)$$

### 1.3 Strict Deployment-Feasibility Model Tiers (No Feature Leakage)
Missing genes cannot provide their own unobserved GC content, exact length, position, or repeat structure at deployment time. We strictly separate three model tiers:

| Model Tier | Allowed Features at Prediction Time | Role |
|---|---|---|
| **Tier 1: Oracle Model** | True reference genome features of gene $k$ (true replicon type, true GC deviation, true gene length, true intragenome repeat fraction, true strain-sharing fraction, true realized coverage) | Upper-bound simulation benchmark ONLY; never deployed |
| **Tier 2: Reference-Assisted Model** | Observed MAG/sample features (CheckM2 completeness/contamination, GUNC CSS, N50, contig count, L50, mapped depth, GC, read length, community complexity) + **prior gene-family / pangenome features from external reference catalogs** (typical replicon class of gene family $k$ — chromosome core vs. accessory vs. plasmid/prophage/GI, median gene-family length, typical copy/repeat propensity, reference lineage GC) | Deployable when querying known gene families (KO, ARG, VF, CAZy, BGC) |
| **Tier 3: Reference-Free Model** | Strictly observable sample-, assembly-, and MAG-level covariates only (MAG completeness, contamination, contig length distribution, depth uniformity, assembly fragmentation, unbinned contig fraction, taxonomic lineage) | Deployable for arbitrary/novel loci without gene-family priors |

### 1.4 Mandatory Mathematical Constraints
1. **Separate replicon strata:** Chromosomal core, chromosomal accessory, genomic islands, prophages, and plasmids are modeled in separate strata (or replicon-specific interaction models), never pooled under a uniform chromosomal loss assumption.
2. **No forced asymptote to 1:** We do **not** impose $C_m \to 100\% \implies P(D_{mgk}=1) \to 1$. Even at CheckM2 completeness $\ge 99\%$, plasmids, prophages, and high-copy repeats retain non-zero structural non-recovery probability.
3. **No unverified $1/\text{N50}$ fracture rate:** Contig fragmentation effects are learned empirically from observed contig-length distributions and realized assembly recovery rather than assuming a homogeneous Poisson break rate $\lambda = 1/\text{N50}$.

---

## 2. MetaReconcile: Read–MAG Evidence Reconciliation

### 2.1 Core Scientific Hypothesis
Read-based profiling and MAG-based quantification frequently disagree due to reference incompleteness, unbinned contigs, assembly fragmentation, closely related strains, and incompatible abundance scales. However, mutually exclusive read partitioning alone eliminates direct double-counting of reads **without** eliminating statistical dependence introduced because contigs and MAGs are constructed from those same reads.

### 2.2 Five Mandatory Comparison Regimes
To test whether a joint model genuinely improves over simpler baselines and to audit same-sample dependence, Gate 0B evaluates five regimes:
1. **Same-sample joint analysis** (reads + MAGs from the same sample)
2. **Read-splitting analysis** (e.g., 50/50 split: half for assembly/binning, half for quantification/reconciliation)
3. **Cross-fitted reference construction** (build MAG catalog on fold $K-1$, quantify held-out fold $k$)
4. **Independent-sample reference expansion** (expand reference from discovery communities, evaluate on independent test communities)
5. **Simple expanded-reference competitive mapping** (standard competitive read mapping against Reference $\cup$ deduplicated QC-passed MAGs, e.g., `Sylph`/`CoverM`/`minimap2`)

**Falsification Rule:** If Regime 5 (simple expanded-reference competitive mapping with explicit abundance-scale normalization) achieves accuracy indistinguishable from a complex joint generative model, the joint generative model will **not** be claimed as an original breakthrough.

### 2.3 Multi-Cause Conflict Attribution & Abundance Scales
- **Abundance scales** are tracked separately and never conflated: `seq_rel_abund`, `ge_rel_abund`, `coverage_depth` (and `cell_rel_abund` is never claimed without external spike-in/Mock efficiency calibration).
- **SingleM** results computed from the same reads are treated as **dependent diagnostic constraints**, never as independent statistical observations.
- **Conflict attribution** allows **multi-label causes** (e.g., simultaneous `Assembly_Fragmentation` + `Strain_Sharing`) plus an explicit `Unresolved` state when causes are non-identifiable.

---

## 3. General Statistical Invariants
1. Every likelihood $p(c \mid \theta)$ must be strictly normalized ($\sum_e p_e = 1$).
2. Non-integer effective sample sizes ($N_{\text{eff}} / \text{VIF}$) are **never** plugged directly into discrete Dirichlet-Multinomial factorial/gamma count likelihoods; overdispersion is parameterized solely via valid concentration parameters $\alpha > 0$ on integer counts or quasi-likelihood/negative-binomial formulations.
3. Non-detection likelihoods integrate strictly over valid compositional support $\pi \in (0, 1)$ (or $\eta \in (-\infty, 0)$ for log-relative abundance).
4. Bayesian posterior variance is **never** equated to frequentist measurement-error variance without simulation verification.
5. All train/calibration/test splits strictly enforce zero leakage across: genome, species, clade, gene family, simulation replicate, and sample (`donor_subject_id`).
