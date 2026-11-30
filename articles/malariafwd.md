# Getting started with malariafwd

`malariafwd` is an R interface to a SLiM + tskit forward simulator of
*Plasmodium vivax*. You run the model from R and analyse its outputs —
including **ground-truth identity-by-descent** from the recorded tree
sequence.

The analysis below reads
[`example_run()`](https://shaziaruybal.github.io/malariafwd/reference/example_run.md),
a small demo run that ships with the package, so this page shows real
output. The chunks that run the model are shown but not run here, since
they need SLiM so run them yourself after checking your setup. To see
what a run of a realistic size looks like, see [A representative
run](https://shaziaruybal.github.io/malariafwd/articles/representative-run.html).

## Setup

To check your local setup use the function
[`check_setup()`](https://shaziaruybal.github.io/malariafwd/reference/check_setup.md).

``` r

library(malariafwd)
check_setup()
```

The model runs the external `slim` binary (SLiM ≥ 5.2) as a subprocess.
The functions for identity by descent (IBD) and the ancestral
recombination graph (ARG) also need Python with `tskit` (≥ 1.0) and
`numpy`, through `reticulate`: with no Python chosen, reticulate sets up
its own environment with them the first time one of these functions runs
(this needs internet once), or set `RETICULATE_PYTHON` to a Python that
has them.

### Running a simulation

Every simulation takes a parameter set using
[`vivax_params()`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md).
The default parameters can be used but can be user-specified as needed
(e.g. changing the number of hosts or the biting rate). More details for
each parameter, its units and the values it may take, can be found in
[`?vivax_params`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md)
and
[`param_info()`](https://shaziaruybal.github.io/malariafwd/reference/param_info.md)
or in the [Parameters
vignette](https://shaziaruybal.github.io/malariafwd/articles/parameters.md).

[`run_sim()`](https://shaziaruybal.github.io/malariafwd/reference/run_sim.md)
launches SLiM and returns a `vivax_run` pointing at the outputs. The
run’s directory appears when the run has finished, and a directory that
already holds a run is not replaced unless you pass `overwrite = TRUE`.
The code chunk below shows you how you could run a first simulation once
you have checked your setup. For this vignette we will explore the demo
`example_run` that is included within the package to allow users to
explore the outputs without having to run a simulation themselves.

``` r

# Code to set up a parameter set and run a first simulation
p   <- vivax_params(N_HOSTS = 100, 
                    N_MOSQ = 250, 
                    BITING_RATE = 0.1, 
                    SIM_DAYS = 548)

# this takes a few seconds on a modern laptop
run <- run_sim(p, 
               seed = 1, 
               outdir = file.path(tempdir(), "demo"))   
```

## Demo simulation

The demo run is included with the package and included several features
to demonstrate the capabilities of the model. The simulation was run
with 60 hosts and 150 mosquitoes for 400 days with imports and case
management.

``` r

library(malariafwd)
run <- example_run()
run
#> <vivax_run> seed 2 
#>   outdir: <tempdir>/malariafwd-example-run-60b2e786 
#>   400 days, 60 hosts, 150 mosquitoes
#>   non-default:
#>     SIM_DAYS                 = 400
#>     N_HOSTS                  = 60
#>     N_FOUNDER_HOSTS          = 16
#>     N_FOUNDER_LINEAGES       = 10
#>     N_MOSQ                   = 150
#>     LAMBDA_OOCYSTS           = 1
#>     LAMBDA_SPOROZOITES       = 1.5
#>     RADCURE_COVERAGE         = 0.3
#>     BLOODCURE_COVERAGE       = 0.5
#>     P_BLOODCURE_SURVIVAL     = 0.1
#>     P_RECRUD_GIVEN_FAIL      = 0.5
#>     P_DETECT_RELAPSE         = 0.5
#>     IMPORT_START             = 1
#>     IMPORT_RATE_PER_TICK     = 0.05
#>   SLiM 5.2, malariafwd 0.1.0
```

The model outputs include **events** (infections, relapses, recoveries,
deaths, etc.) and **state** (the daily state of every host). The events
are stored in `events.tsv` and the state in `state.tsv`. The run’s
directory also holds the tree sequence (`.trees`) and a summary of the
parameters used (`params.tsv`).

You can use
[`load_events()`](https://shaziaruybal.github.io/malariafwd/reference/load_events.md)
and
[`load_state()`](https://shaziaruybal.github.io/malariafwd/reference/load_state.md)
to read the events and state data, respectively.
[`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md)
gives the run’s epidemiology: prevalence, the complexity of infection
(COI, the distinct lineages in an infected host), the entomological
inoculation rate (EIR, infectious bites per person-year), the force of
infection (FOI, new clones from bites and imports) and the molecular
force of blood-stage infection (molFOB, new clones from bites, imports
and relapses):

``` r

ev <- load_events(run)      # one row per event; ?events.tsv describes the columns
st <- load_state(run)       # per-tick host state
s  <- summarise_run(run)    # over the second half of the run
knitr::kable(data.frame(metric = names(s),
                        value = vapply(s, function(x) format(x, digits = 3), character(1))),
             row.names = FALSE, col.names = c("Metric", "Value"))
```

| Metric                    | Value |
|:--------------------------|:------|
| from_tick                 | 201   |
| to_tick                   | 400   |
| n_days                    | 200   |
| exclude_masked            | FALSE |
| extinct                   | FALSE |
| extinct_tick              | NA    |
| never_started             | FALSE |
| prevalence_frac           | 0.25  |
| coi_mean                  | 1.34  |
| coi_median                | 1     |
| polyclonal_frac           | 0.256 |
| hypnozoites_per_host      | 1.71  |
| eir_per_py                | 3.68  |
| foi_per_py                | 2.92  |
| molfob_clones_per_py      | 6.72  |
| molfob_episodes_per_py    | 6.78  |
| relapses_per_py_at_risk   | 5.56  |
| relapse_frac_episodes     | 0.561 |
| relapse_frac_acquisitions | 0.566 |
| imported_frac             | 0.135 |
| n_imported                | 13    |
| n_local_reinfection       | 83    |
| n_relapse                 | 125   |
| n_relapse_masked          | 69    |
| n_recrudescence           | 2     |
| n_bloodstage_courses      | 58    |
| person_years              | 32.9  |
| person_years_at_risk      | 22.5  |

## Run “diagnostics”

[`plot_diagnostics()`](https://shaziaruybal.github.io/malariafwd/reference/plot_diagnostics.md)
can be used to check the key epidemiological features of the run:
prevalence, incidence and force of infection by origin (FOI vs molFOB),
complexity of infection (COI), the hypnozoite reservoir size per host,
and circulating-lineage richness over time. This can be used to
sense-check the run and spot extinction, saturation, or non-stationarity
at a glance.

``` r

plot_diagnostics(run)
```

![](malariafwd_files/figure-html/unnamed-chunk-6-1.png)

## Classifying cases

You can use
[`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md)
to classify each case by its true origin: relapse, reinfection, or
import. This is useful for evaluating the performance of diagnostic
tests or other analyses that attempt to classify cases based on observed
data.

``` r

cs <- classify_cases(ev)                           # each case by TRUE origin
cs
#>       tick human_id episode_id lineage_id oocyst_id pedigree_id
#>      <int>    <int>     <char>     <char>     <int>       <int>
#>   1:    13       10      10:13          7         8          51
#>   2:    17       36      36:17         82        -1          82
#>   3:    28       40      40:28          4        23          98
#>   4:    33       10      10:33          7         8         121
#>   5:    33       10      10:33        127        -1         127
#>  ---                                                           
#> 295:   396       58     58:396        649       418        1648
#> 296:   396        4      4:396        697       852        1653
#> 297:   397       36     36:397        697       828        1663
#> 298:   398        6      6:398       1005       680        1669
#> 299:   398       58     58:398       1279       745        1670
#>                 origin imported detected into_patent_lineage
#>                 <char>   <lgcl>    <int>              <lgcl>
#>   1: local reinfection    FALSE        1               FALSE
#>   2:          imported     TRUE        1               FALSE
#>   3: local reinfection    FALSE        1               FALSE
#>   4:           relapse    FALSE        1                TRUE
#>   5:          imported     TRUE        1               FALSE
#>  ---                                                        
#> 295:           relapse    FALSE        0                TRUE
#> 296: local reinfection    FALSE        1               FALSE
#> 297: local reinfection    FALSE        1               FALSE
#> 298:           relapse    FALSE        1                TRUE
#> 299:           relapse    FALSE        1                TRUE
```

## Plots

The plot shows the prevalence of each host state over time, for instance
active blood-stage infections or hypnozoite carriers.

``` r

plot_host_state_prevalence(host_state_prevalence(st))
```

![](malariafwd_files/figure-html/unnamed-chunk-8-1.png)

The plot below shows the time to relapse for all relapses in the run,
which is useful for evaluating the performance of diagnostic tests or
other analyses that attempt to classify cases based on observed data.

``` r

plot_relapse_km(time_to_relapse(run))
```

![](malariafwd_files/figure-html/unnamed-chunk-9-1.png)

## Ground-truth IBD

The IBD between every pair of genomes is recorded in the tree sequence,
so you can get the ground-truth IBD for any pair of genomes. These
functions interface with Python and `tskit` via the `reticulate` R
package.

[`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
computes genome-wide IBD from the tree sequence, keyed by pedigree id.
It stores the number of genomes, pairwise comparisons and minimum IBD
segment where specified (eg 1000bp).

``` r

x  <- ibd_pairs(run, ids = cs$pedigree_id)
x                                                  # genomes, pairs, and where they came from
#> <vivax_ibd> 299 genomes, 44551 pairs, min_span 1000 bp
#>   segments: not computed
#>   from <tempdir>/malariafwd-example-run-60b2e786/plasmo.trees, ending on tick 400
```

[`ibd_lookup()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_lookup.md)
reads a pair’s IBD (`NA` for a genome the object does not hold). A
relapse is always clonal to the hypnozoite batch it reactivated from
(IBD = 1).

``` r

ibd_lookup(x, cs$pedigree_id[1], cs$pedigree_id[2])
#> [1] 0
```

We can take a look at the pairwise IBD distribution among all pairs in
our simulation:

``` r

x$pairs |>
  ggplot2::ggplot(ggplot2::aes(x = ibd)) + 
      ggplot2::geom_histogram(binwidth = 0.1) + 
      ggplot2::theme_bw()
```

![](malariafwd_files/figure-html/unnamed-chunk-12-1.png)

You can use the
[`recurrences()`](https://shaziaruybal.github.io/malariafwd/reference/recurrences.md)
function to get the IBD between each recurrence and its host’s earlier
episodes. This is useful for evaluating the performance of diagnostic
tests or other analyses that attempt to classify cases based on observed
data.

``` r

head(recurrences(ev, ibd = x))                     # each recurrence vs the host's earlier episodes
#>    human_id episode_id  tick pedigree_id lineage_id            origin imported
#>       <int>     <char> <int>       <int>     <char>            <char>   <lgcl>
#> 1:        2      2:237   237         596          2           relapse    FALSE
#> 2:        2      2:284   284         766          7 local reinfection    FALSE
#> 3:        2      2:284   284         766          7 local reinfection    FALSE
#> 4:        2      2:298   298         828          2           relapse    FALSE
#> 5:        2      2:298   298         828          2           relapse    FALSE
#> 6:        2      2:298   298         828          2           relapse    FALSE
#>    detected into_patent_lineage prior_episode_id prior_tick prior_pedigree_id
#>       <int>              <lgcl>           <char>      <int>             <int>
#> 1:        1                TRUE            2:230        230               577
#> 2:        1               FALSE            2:230        230               577
#> 3:        1               FALSE            2:237        237               596
#> 4:        0               FALSE            2:230        230               577
#> 5:        0               FALSE            2:237        237               596
#> 6:        0               FALSE            2:284        284               766
#>    prior_lineage_id      prior_origin prior_imported prior_detected days_since
#>              <char>            <char>         <lgcl>          <int>      <int>
#> 1:                2 local reinfection          FALSE              1          7
#> 2:                2 local reinfection          FALSE              1         54
#> 3:                2           relapse          FALSE              1         47
#> 4:                2 local reinfection          FALSE              1         68
#> 5:                2           relapse          FALSE              1         61
#> 6:                7 local reinfection          FALSE              1         14
#>      ibd
#>    <num>
#> 1:     1
#> 2:     0
#> 3:     0
#> 4:     1
#> 5:     1
#> 6:     0
```

The
[`new_infection_diversity()`](https://shaziaruybal.github.io/malariafwd/reference/new_infection_diversity.md)
function computes the background relatedness of the population (i.e.,
not within-host diversity but rather between-host IBD).

``` r

new_infection_diversity(run)                       # relatedness of the transmitting population
#>      win  days     n n_pairs  mean_ibd clonal_frac n_lineages
#>    <int> <int> <int>   <int>     <num>       <num>      <int>
#> 1:   201   200    96    4560 0.1263772   0.1243421         43
```

[`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
counts all shared ancestry, however far back it goes. Ask for `segments`
to get the shared blocks themselves: each a maximal stretch inherited
from one common ancestor, cut at the chromosome junctions, and tagged
with that ancestor. See
[`?ibd_pairs`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
for more information on `mrca_time` and `depth`. The example below shows
the first 50 genomes’ pairwise IBD segments, and then the IBD from
ancestors of the last six months only.

``` r

sg <- ibd_pairs(run, ids = cs$pedigree_id[1:50], segments = TRUE)
head(sg$segments)    # a, b, chrom, start, end, gstart, gend, length, mrca_id, mrca_time, depth
#>        a     b chrom start     end  gstart    gend  length mrca_id mrca_time
#>    <int> <int> <int> <num>   <num>   <num>   <num>   <num>   <int>     <num>
#> 1:    51   121     1     0 1021664       0 1021664 1021664      23       397
#> 2:    51   121     2     0  956327 1021664 1977991  956327      23       397
#> 3:    51   121     3     0  896704 1977991 2874695  896704      23       397
#> 4:    51   121     4     0 1012024 2874695 3886719 1012024      23       397
#> 5:    51   121     5     0 1524814 3886719 5411533 1524814      23       397
#> 6:    51   121     6     0 1042791 5411533 6454324 1042791      23       397
#>    depth
#>    <num>
#> 1:    10
#> 2:    10
#> 3:    10
#> 4:    10
#> 5:    10
#> 6:    10
## IBD from ancestors of the last six months only
head(sg$segments[depth <= 180, .(ibd_180 = sum(length) / sg$sequence_length), by = .(a, b)])
#>        a     b   ibd_180
#>    <int> <int>     <num>
#> 1:    51   121 1.0000000
#> 2:    51   134 1.0000000
#> 3:    51   152 1.0000000
#> 4:    51   253 0.4667196
#> 5:    51   261 0.4667196
#> 6:    51   281 1.0000000
```

## More advanced features

See
[`?run_sim`](https://shaziaruybal.github.io/malariafwd/reference/run_sim.md),
[`?ibd_pairs`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
and
[`?malariafwd`](https://shaziaruybal.github.io/malariafwd/reference/malariafwd-package.md),
the [model
description](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html),
and the [design
decisions](https://shaziaruybal.github.io/malariafwd/DECISIONS.html) for
more.

### Parallel sweeps

You may want to run several parameter sets, each with several seeds, to
explore the model’s behaviour.
[`run_grid()`](https://shaziaruybal.github.io/malariafwd/reference/run_grid.md)
does this in parallel, and
[`load_grid()`](https://shaziaruybal.github.io/malariafwd/reference/load_grid.md)
reads back the results.

[`run_grid()`](https://shaziaruybal.github.io/malariafwd/reference/run_grid.md)
runs every (parameter set × seed) in parallel via the `future` backend.
Set `workers` to the cores you can spare for a quick local multisession;
for a cluster, set
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
yourself and leave `workers = NULL`. Every set, and every cell’s
directory, is checked before any cell starts. A cell that already holds
its run is not run again, so calling
[`run_grid()`](https://shaziaruybal.github.io/malariafwd/reference/run_grid.md)
again with the same arguments resumes a grid that stopped part-way, and
adding seeds runs only the new cells. `grid.tsv` in the grid’s directory
records every cell, and
[`load_grid()`](https://shaziaruybal.github.io/malariafwd/reference/load_grid.md)
reads it back.

``` r

sets <- list(
  low  = vivax_params(BITING_RATE = 0.06),
  high = vivax_params(BITING_RATE = 0.12)
)
base <- file.path(tempdir(), "sweep")
res  <- run_grid(sets, seeds = 1:10, outdir_base = base, workers = 2)   # 20 short runs, about 10 s
res   # one row per cell: set, seed, outdir, ok, skipped, error, extinct_tick, never_started,
      # elapsed_s, finished, slim_version, malariafwd_version, and BITING_RATE, which varies
load_grid(base)   # the same table, from grid.tsv
```
