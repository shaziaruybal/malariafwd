# malariafwd — ongoing and future work

What is planned for later versions, and what is already under way. The
[model
description](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html)
says what the model does today, and which of its defaults are
assumptions a result should be swept against ([sensitivity analysis
considerations](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#sensitivity-analysis-considerations));
[design
decisions](https://shaziaruybal.github.io/malariafwd/DECISIONS.html)
says why the model is the way it is.

## Planned extensions and ongoing work

Ongoing work and planned extensions to the model and the R package
functionality.

| extension | motivation |
|----|----|
| Genotyping each hypnozoite independently of the inoculated primaries | at present a bite’s hypnozoites are clones of the genotypes it brings to the blood, so the reservoir is a subset of the blood-stage infection; this change makes it emergent. |
| Structured import source pool | currently imports are unrelated founders, so import detection is an upper bound. The source population should be modelled to reflect the true dynamics of importation, for instance, a population of infected individuals in a neighboring region may be genetically similar but very distant importation may be completed unrelated. The model will be extended to include a structured source population. |
| Immunity and density-dependence | currently there is no immunity or density-dependent effects in the model, but these will be implemented as part of future extensions. |
| Post-treatment prophylaxis | a course leaves no period of drug protection, so a treated host can be reinfected or relapse the next day, which overstates recurrence after treatment (section 11 of the model description); planned, with protection that wanes after each course |
| Calibration of the treatment and recurrence machinery | including a chloroquine-resistant setting, in which recrudescence is material rather than negligible |
| Founder genomes from recombuddy | We plan to explore integrations with the `recombuddy` package where synthetic ancestral genomes can be quickly generated from real data (eg MalariaGEN genomes). This could be used for the root genomes in the simulation so that allele frequencies and linkage disequilibrium are realistic |
| Realistic sequence data: msprime and a sequencing model | the genome is neutral, with no mutation, and [`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md) paints alleles on unrelated root genomes with flat error and missingness rates. Recapitation with msprime (`recapitate()`) would give the founder genomes a shared coalescent history, and so background relatedness and linkage disequilibrium; neutral mutations overlaid on the genealogy (`sim_mutations()`) would give sequence data; and a genotyping model for real data, with read depth and sequencing error to make the VCFs realistic. |
| Burden-scaled inoculum | sporozoite inoculum tracks salivary-gland load (Kanatani et al. 2024); heavily-infected mosquitoes should seed proportionally more |
| Per-oocyst productivity | We assume equal per-oocyst ‘weights’, however there may be heterogeneity in the number of sporozoites produced by each oocyst. E.g. Childs & Prosper (2017) draw ~3,000 sporozoites an oocyst, Poisson, 20% of which reach the glands, so an early or productive oocyst would dominate |
| Origin-dependent detection | to separate active vs passive surveillance |
| Richer VCF output: `AF`, within-sample frequencies and phase | [`write_vcf()`](https://shaziaruybal.github.io/malariafwd/reference/write_vcf.md) reports only `PLAF`, the frequency the root genomes were painted with, and collapses a host sample to unphased `0/0` / `0/1` / `1/1`, which says only that both alleles are present. Each clone’s allele is recorded, so a host sample’s phase is known exactly and could be written as phased polyploid calls, one allele per clone, beside `AF` among the samples written and the true within-sample ALT frequency that mixed-infection deconvolution sets out to recover. Simulated read depth would let `AD` and `DP` make the files read like real data. |
| Sample and genome naming | clone samples are named by their bare pedigree id (`51`), which VCF allows but which makes an awkward column name downstream, and clone, genome, lineage and genotype each mean something different across the outputs; the most informative convention needs thinking through |
| Fate determination (`P_HYPNOZOITE`) | 0.58–0.63 of liver-stage parasites became hypnozoites in culture, depending on the patient isolate (Vantaux et al. 2022); This will be explored in future since it would make ν emergent but trades one well-identified parameter for two poorly-identified ones with little empriical evidence. |
| Spatial structure / heterogeneous biting | currently homogeneous mixing |
| Vector fitness cost of burden | `MAX_LINEAGES_PER_MOSQ` is a hard cap with no graded effect; mosquito bottleneck simulations may be revisited |
