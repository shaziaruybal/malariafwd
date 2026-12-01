# Changelog

## malariafwd 0.1.0

The first release. malariafwd runs a forward, individual-based
simulation of *Plasmodium vivax* transmission and genetics from R, and
reads its recorded genealogy and infection origins as ground truth: who
infected whom, whether each recurrence is a relapse, a reinfection or a
recrudescence, and how related any two parasite genomes are. It is a
pre-release: the interface and the model may change before 1.0.0. It
needs SLiM 5.2 or newer, and Python with tskit for the relatedness
functions;
[`check_setup()`](https://shaziaruybal.github.io/malariafwd/reference/check_setup.md)
reports both.

### What it contains

- **The model**, in SLiM with tskit tree-sequence recording: day-by-day
  human-mosquito transmission with superinfection; a hypnozoite
  reservoir whose batches activate (relapse) or die; case management,
  radical cure, mass drug administration and recrudescence; meiosis in
  the mosquito on the 14 chromosomes of the PvP01 reference genome
  (whole genome simulation); importation, vector control, seasonality
  and resurgence. Everything beyond the core is off by default.
- **Running it**:
  [`vivax_params()`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md),
  with every parameter described in
  [`?vivax_params`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md)
  and
  [`param_info()`](https://shaziaruybal.github.io/malariafwd/reference/param_info.md);
  [`run_sim()`](https://shaziaruybal.github.io/malariafwd/reference/run_sim.md);
  [`run_grid()`](https://shaziaruybal.github.io/malariafwd/reference/run_grid.md),
  for parallel sweeps that resume where they stopped.
- **An example run**:
  [`example_run()`](https://shaziaruybal.github.io/malariafwd/reference/example_run.md)
  returns a small demo run that ships with the package, so every
  function that reads a run can be tried without SLiM.
- **Ground truth**:
  [`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md),
  [`episodes()`](https://shaziaruybal.github.io/malariafwd/reference/episodes.md),
  [`recurrences()`](https://shaziaruybal.github.io/malariafwd/reference/recurrences.md),
  [`transmission_links()`](https://shaziaruybal.github.io/malariafwd/reference/transmission_links.md),
  [`classify_chain()`](https://shaziaruybal.github.io/malariafwd/reference/classify_chain.md)
  and
  [`rc_by_origin()`](https://shaziaruybal.github.io/malariafwd/reference/rc_by_origin.md),
  with
  [`classify_travel()`](https://shaziaruybal.github.io/malariafwd/reference/classify_travel.md)
  for what a travel-history rule concludes instead.
- **Relatedness**:
  [`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
  and
  [`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md)
  read identity-by-descent from the tree sequence;
  [`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md)
  and
  [`write_vcf()`](https://shaziaruybal.github.io/malariafwd/reference/write_vcf.md)
  paint marker genotypes on the genealogy, with the truth behind every
  call;
  [`arg_tmrca()`](https://shaziaruybal.github.io/malariafwd/reference/arg_tmrca.md)
  and
  [`arg_summary()`](https://shaziaruybal.github.io/malariafwd/reference/arg_summary.md)
  describe the genealogy itself.
- **Summaries and plots**:
  [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md),
  [`force_of_infection()`](https://shaziaruybal.github.io/malariafwd/reference/force_of_infection.md),
  [`relapse_fraction()`](https://shaziaruybal.github.io/malariafwd/reference/relapse_fraction.md),
  [`new_infection_diversity()`](https://shaziaruybal.github.io/malariafwd/reference/new_infection_diversity.md),
  [`plot_diagnostics()`](https://shaziaruybal.github.io/malariafwd/reference/plot_diagnostics.md)
  and the other `plot_*()` functions.
- **Validation**: the scripts in `inst/validation`, installed under
  `system.file("validation", package = "malariafwd")`, audit the event
  log, the host states, the tree sequence and the IBD against what the
  model must produce, and check that each parameter moves the outputs
  the way it should.

### Limitations

- For several parameters you may need to run sensitivity sweeps and
  check calibration targets against the literature. For instance, no
  empirical study has measured how many genotypes a natural bite
  delivers. At the defaults (`LAMBDA_OOCYSTS` and `LAMBDA_SPOROZOITES`
  of 2) a bite can co-transmit several. See [Choosing
  parameters](https://shaziaruybal.github.io/malariafwd/articles/parameters.html).
- Imported parasites are unrelated to local ones, so an import-detection
  result is an upper bound.
- Immunity is not modelled. There are no within-host densities, no
  post-treatment prophylaxis and no spatial structure or heterogeneity.

The README also lists limitations. The [model
description](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html)
gives the model in full, with its assumptions and its validation, and
the [design
decisions](https://shaziaruybal.github.io/malariafwd/DECISIONS.html)
give the reasons for each modelling choice.

### In development

- **Each hypnozoite genotyped independently of the bite’s primary
  infections**, so that a relapse can differ from the primary of its own
  bite.
- **A structured source population for imports**, so that imported
  parasites carry real ancestry and can be related to one another.
- **Post-treatment prophylaxis**: protection that wanes after each
  course.
- **More extensive calibration of the treatment and recurrence
  machinery**, including a chloroquine-resistant setting, in which
  recrudescence is material rather than negligible.
- **Realistic sequence data**: recapitation with msprime, so that the
  founder genomes share a coalescent history, and neutral mutations
  overlaid on the genealogy, then a genotyping model for real data, with
  read depth and sequencing error as in
  [KR_simulator](https://mrc-ide.github.io/KR_simulator/), to write
  realistic VCFs.

The [roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html)
lists every planned extension with its motivation and ongoing work.
