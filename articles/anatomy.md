# Reading the outputs

A single `malariafwd` run writes a handful of files into its output
directory. This vignette tours them — what each output means and how to
explore it. It reads
[`example_run()`](https://shaziaruybal.github.io/malariafwd/reference/example_run.md),
a demo run that ships with the package: 60 hosts and 150 mosquitoes for
400 days, with imports and case management so that every kind of case
occurs (e.g. imported and recurdescent in addition to
reinfections/relapses). The chunks that read the tree sequence need
Python with tskit (see
[`check_setup()`](https://shaziaruybal.github.io/malariafwd/reference/check_setup.md)).

## Run one simulation

If you choose to run your own simulation and explore the outputs by
following along, run the below code. Otherwise, start from the next
section which reads the demo run
[`example_run()`](https://shaziaruybal.github.io/malariafwd/reference/example_run.md).

``` r

p   <- vivax_params(N_HOSTS = 100, N_MOSQ = 250, BITING_RATE = 0.1, SIM_DAYS = 548)
run <- run_sim(p, seed = 1, outdir = file.path(tempdir(), "anatomy"))   # a few seconds on a laptop
```

## Start from the demo simulation

Read in the demo run,
[`example_run()`](https://shaziaruybal.github.io/malariafwd/reference/example_run.md).

``` r

library(malariafwd)
run <- example_run()
dir(run$outdir)
#> [1] "cmdline.txt"  "DONE"         "events.tsv"   "model.slim"   "params.tsv"  
#> [6] "plasmo.trees" "run.log"      "state.tsv"
```

`run` points at the output directory, which holds:

- `events.tsv` — every discrete event (infections, clearances, relapses,
  mosquito uptake …)
- `state.tsv` — per-tick/daily state of every host and mosquito
- `plasmo.trees` — the tskit tree sequence (the genealogy behind IBD)
- `params.tsv`, `cmdline.txt`, `model.slim`, `run.log` — provenance of
  the run
- `DONE` — written last: when the run finished, a key of its parameters
  and seed.

[`?events.tsv`](https://shaziaruybal.github.io/malariafwd/reference/malariafwd-outputs.md)
and
[`?state.tsv`](https://shaziaruybal.github.io/malariafwd/reference/malariafwd-outputs.md)
describe every column.

### The event log

Every row of `events.tsv` carries an `event_type`.
[`event_types()`](https://shaziaruybal.github.io/malariafwd/reference/event_types.md)
is the dictionary:

``` r

knitr::kable(event_types())
```

| event_type | stage | ends_episode | is_onset | description |
|:---|:---|:---|:---|:---|
| vh_inoculation | blood | FALSE | TRUE | new local mosquito-borne blood-stage infection |
| vh_inoculation_import | blood | FALSE | TRUE | imported blood-stage infection |
| vh_inoculation_seed | blood | FALSE | TRUE | founder blood-stage infection (burn-in seeding) |
| vh_inoculation_no_take | blood | FALSE | FALSE | a bite established neither a blood-stage infection nor hypnozoites (P_PRIMARY failed and the batch drew 0) |
| vh_inoculation_import_no_take | blood | FALSE | FALSE | an importation established neither compartment (P_PRIMARY failed and the batch drew 0), or its host was at MAX_MOI |
| hypnozoite_activation | blood | FALSE | TRUE | hypnozoite activates -\> a blood-stage relapse (clonal to its origin) |
| recrudescence | blood | FALSE | TRUE | a suppressed clone re-expands to patency after a failed course; mints a new genome clonal to the holder (P_RECRUD_GIVEN_FAIL) |
| human_clearance | blood | TRUE | FALSE | blood-stage infection clears naturally |
| case_bloodstage_clear | blood | TRUE | FALSE | blood-stage infection cleared by case-based treatment (BLOODCURE_COVERAGE) |
| mda_bloodstage_clear | blood | TRUE | FALSE | blood-stage infection cleared by mass drug administration (MDA_TICK), also one that became patent earlier that day (the day’s imports arrive after the round) |
| mda_subpatent_clear | blood | FALSE | FALSE | a suppressed clone cleared by MDA, so it never recrudesces; its patent episode had already ended at bloodcure_subpatent |
| bloodcure_subpatent | blood | TRUE | FALSE | a clone survived treatment but was suppressed BELOW PATENCY; the patent episode ends here and the clone recrudesces later (P_RECRUD_GIVEN_FAIL), unless an MDA round clears it first (mda_subpatent_clear) |
| bloodcure_given | blood | FALSE | FALSE | a blood-stage course is given to a host (BLOODCURE_COVERAGE) |
| radcure_given | liver | FALSE | FALSE | radical cure is given to a host, nested inside a blood-stage course |
| radcure_failure | liver | FALSE | FALSE | radical cure was given but the whole reservoir survived (RADCURE_MODE = person) |
| bloodcure_persist | blood | FALSE | FALSE | a blood-stage clone survived treatment and continues at full density (P_BLOODCURE_SURVIVAL) |
| mda_bloodcure_given | blood | FALSE | FALSE | a blood-stage course is given by MDA to a host not empty at the round (MDA_COVERAGE) |
| mda_radcure_given | liver | FALSE | FALSE | radical cure is given by MDA |
| mda_radcure_failure | liver | FALSE | FALSE | MDA radical cure given but the whole reservoir survived |
| hypnozoite_clearance | liver | FALSE | FALSE | a hypnozoite dies / clears in the liver |
| radcure_hypnozoite_clear | liver | FALSE | FALSE | hypnozoite reservoir thinned by case-based radical cure (RADCURE_COVERAGE) |
| mda_hypnozoite_clear | liver | FALSE | FALSE | hypnozoite reservoir thinned by MDA |
| hv_uptake_clonal | vector | FALSE | FALSE | mosquito takes up a clonal (selfed) oocyst genotype |
| hv_uptake_recombinant | vector | FALSE | FALSE | mosquito takes up a recombinant (outcrossed) oocyst genotype |
| mosq_death | vector | FALSE | FALSE | a parasite genome lost when an infected mosquito dies: one row per genome it carried |

The events object is read as a `data.table`.

``` r

ev <- load_events(run)                 # a data.table
ev[, .N, by = event_type][order(-N)]   # how many of each event type
#>                   event_type     N
#>                       <char> <int>
#>  1:               mosq_death  1206
#>  2:         hv_uptake_clonal   797
#>  3:           vh_inoculation   206
#>  4:    hypnozoite_activation   158
#>  5:          human_clearance   140
#>  6:    case_bloodstage_clear   138
#>  7:    hv_uptake_recombinant   114
#>  8:          bloodcure_given    83
#>  9:     hypnozoite_clearance    47
#> 10:    vh_inoculation_import    41
#> 11: radcure_hypnozoite_clear    29
#> 12:            radcure_given    22
#> 13:      vh_inoculation_seed    16
#> 14:        bloodcure_persist    11
#> 15:          radcure_failure     5
#> 16:      bloodcure_subpatent     5
#> 17:            recrudescence     5
```

Classify each blood-stage clone onset (“case”) by its true origin: one
row per clone, and the clones that became patent in one host on one day
share an `episode_id`. There are **four** origins: `relapse` (a
hypnozoite activated), `imported`, `local reinfection`, and
`recrudescence` (a clone that survived a treatment course, was
suppressed below patency, and re-expanded). The fourth only appears when
treatment can fail *and* `P_RECRUD_GIVEN_FAIL > 0`. At the shipped
defaults there is no treatment at all, so a default run shows three
classification types. The example demo run has case management with
recrudescence on, so it shows all four:

``` r

cs <- classify_cases(ev)
cs[, .N, by = origin]
#>               origin     N
#>               <char> <int>
#> 1: local reinfection   113
#> 2:          imported    23
#> 3:           relapse   158
#> 4:     recrudescence     5
```

Every episode of a host after its first is a recurrence.
[`recurrences()`](https://shaziaruybal.github.io/malariafwd/reference/recurrences.md)
pairs each with the host’s earlier episodes, with both sides’ true
origins;
[`episodes()`](https://shaziaruybal.github.io/malariafwd/reference/episodes.md)
gives every clone’s span.

``` r

rec <- recurrences(ev)
rec[, .N, by = .(origin, prior_origin)]
#>                origin      prior_origin     N
#>                <char>            <char> <int>
#>  1:           relapse local reinfection   339
#>  2: local reinfection local reinfection   112
#>  3: local reinfection           relapse   158
#>  4:           relapse           relapse   428
#>  5:          imported local reinfection    10
#>  6:          imported           relapse     8
#>  7:           relapse          imported    57
#>  8:     recrudescence local reinfection    11
#>  9:     recrudescence           relapse    19
#> 10:     recrudescence          imported     2
#> 11: local reinfection          imported    24
#> 12:           relapse     recrudescence     6
#> 13: local reinfection     recrudescence     3
#> 14:          imported          imported     1
```

### Epidemiology over time

[`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md)
gives prevalence, the complexity of infection (COI, the distinct
lineages in an infected host), the entomological inoculation rate (EIR),
the force of infection from bites and imports (FOI) and the molecular
force of blood-stage infection, which adds the relapses (molFOB):

``` r

s <- summarise_run(run)     # over the second half of the run (assuming first half is burn-in)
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

[`force_of_infection()`](https://shaziaruybal.github.io/malariafwd/reference/force_of_infection.md)
counts the new cases in each 30-day window of the run, by origin (`bin`
sets the width): `n` is the count and `rate` the same per host-year.
Imports and local reinfections together give the force of infection
(FOI); adding relapses gives the molecular force of blood-stage
infection (molFOB). Recrudescences are listed too, but they re-expand a
clone already counted, so they are part of neither.

``` r

foi <- force_of_infection(run, split_imported = FALSE)
head(foi, 10)   
#> Key: <win>
#>       win            origin     n  days      rate is_acquisition
#>     <int>            <fctr> <int> <int>     <num>         <lgcl>
#>  1:     0          imported     1    29 0.2097701           TRUE
#>  2:     0 local reinfection     2    29 0.4195402           TRUE
#>  3:     0           relapse     0    29 0.0000000           TRUE
#>  4:     0     recrudescence     0    29 0.0000000          FALSE
#>  5:    30          imported     3    30 0.6083333           TRUE
#>  6:    30 local reinfection     3    30 0.6083333           TRUE
#>  7:    30           relapse     4    30 0.8111111           TRUE
#>  8:    30     recrudescence     0    30 0.0000000          FALSE
#>  9:    60          imported     2    30 0.4055556           TRUE
#> 10:    60 local reinfection     5    30 1.0138889           TRUE
```

### Who infected whom

Every infection in the simulation has a true ‘ground-truth’ infector:
the genome(s) a mosquito took up before the bite. A bite can also seed
hypnozoites, so the true infector refers to the original inoculation
event. Only local infections are target ‘infectees’. Imports, founders,
the relapses of an import’s batch and recrudescences never are, though
each can be a source infector.

The funcion
[`transmission_links()`](https://shaziaruybal.github.io/malariafwd/reference/transmission_links.md)
counts the number of secondary infections each infector caused, by the
kind of transmission: through a bite’s blood stage (“direct”), or a
relapse (“liver”).

``` r

links <- transmission_links(ev)
links[, .(infected = sum(weight)), by = kind]     # through a bite's blood stage, or a relapse
#>      kind infected
#>    <char>    <num>
#> 1: direct      113
#> 2:  liver      132
```

[`rc_by_origin()`](https://shaziaruybal.github.io/malariafwd/reference/rc_by_origin.md)
counts the mean number of secondary cases each case caused, by the
case’s true origin.

``` r

rc_by_origin(run, from = 100)  
#>               origin n_cases n_secondary        Rc onward_frac
#>               <fctr>   <int>       <num>     <num>       <num>
#> 1:          imported      16           2 0.1250000   0.0625000
#> 2: local reinfection     102          64 0.6274510   0.1862745
#> 3:           relapse     151         119 0.7880795   0.2185430
#> 4:     recrudescence       5           0 0.0000000   0.0000000
```

### A single host’s trajectory

`state.tsv` records every host each tick. Take the host with the most
relapses and plot its blood-stage clones, a colour for each lineage, and
its dormant hypnozoites through time:

Use `plot_host_trajectory` to quickly inspect the trajectory for one
host. In this example we choose those with the most relapses as an
illustrative example.

``` r

st <- load_state(run)      # each host's state, day by day
```

``` r

h  <- ev[event_type == "hypnozoite_activation", .N, by = human_id][order(-N), human_id[1]]
plot_host_trajectory(run, host_id = h)
```

![](anatomy_files/figure-html/unnamed-chunk-13-1.png)

### All hosts’ states over time

Use
[`plot_host_state_prevalence()`](https://shaziaruybal.github.io/malariafwd/reference/plot_host_state_prevalence.md)
to plot the prevalence of different host states over time. Hosts by
state over time: uninfected, patent without or with hypnozoites,
subpatent only, and hypnozoites only:

``` r

plot_host_state_prevalence(host_state_prevalence(st))
```

![](anatomy_files/figure-html/unnamed-chunk-14-1.png)

### The reservoir and relapses

The hypnozoite reservoir is the model’s distinctive,
otherwise-unobservable compartment. You can access it through
[`host_state_prevalence()`](https://shaziaruybal.github.io/malariafwd/reference/host_state_prevalence.md),
which counts the mean number of hypnozoites per host each day. The mean
is over all hosts, not just those with hypnozoites.

``` r

hs <- unique(host_state_prevalence(st)[, .(tick, hypnozoites_per_host)])
hs[tick %% 50 == 0]                          # mean hypnozoites per host, every 50 days
#>     tick hypnozoites_per_host
#>    <int>                <num>
#> 1:    50            0.1500000
#> 2:   100            0.5333333
#> 3:   150            0.5500000
#> 4:   200            0.8166667
#> 5:   250            0.8000000
#> 6:   300            1.8833333
#> 7:   350            2.4333333
#> 8:   400            2.3000000
```

[`relapse_fraction()`](https://shaziaruybal.github.io/malariafwd/reference/relapse_fraction.md)
counts the fraction of all blood-stage infections that are relapses, and
[`coi_distribution()`](https://shaziaruybal.github.io/malariafwd/reference/coi_distribution.md)
counts the complexity of infection (COI) over the infected host-days.
Both are summary statistics of the run’s epidemiology.

``` r

relapse_fraction(ev)                         # two readings, per episode and per acquisition: equal unless recrudescence is on
#>    n_relapse n_new_infection n_recrudescence relapse_frac_episodes
#>        <int>           <int>           <int>                 <num>
#> 1:       158             136               5             0.5284281
#>    relapse_frac_acquisitions
#>                        <num>
#> 1:                  0.537415
coi_distribution(st)                         # COI over the infected host-days: counts and shares
#>    moi_active     n        frac
#>         <int> <int>       <num>
#> 1:          1  3842 0.792164948
#> 2:          2   820 0.169072165
#> 3:          3   132 0.027216495
#> 4:          4    47 0.009690722
#> 5:          5     9 0.001855670
```

### Relapse timing

The time from a batch’s inoculation to its first relapse is a key
epidemiological quantity.
[`time_to_relapse()`](https://shaziaruybal.github.io/malariafwd/reference/time_to_relapse.md)
gives the days to each batch’s first relapse, and
[`plot_relapse_km()`](https://shaziaruybal.github.io/malariafwd/reference/plot_relapse_km.md)
draws the Kaplan-Meier survival curve of those times.

``` r

plot_relapse_km(time_to_relapse(run))        # time to each batch's first relapse (Kaplan-Meier)
```

![](anatomy_files/figure-html/unnamed-chunk-17-1.png)

### Ground-truth identity-by-descent (IBD)

You can use `event_type` to access different stratifications of IBD, for
instance use `event_type == hypnozoite_activation` to get the IBD
between each relapse and its batch of origin. The
[`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
function computes the IBD for a set of pairs, and
[`ibd_lookup()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_lookup.md)
returns the IBD for a specific pair. The below example shows that each
relapse is fully clonal (IBD 1) with its batch of origin.

``` r

rel <- ev[event_type == "hypnozoite_activation" & parent1_pedigree_id != -1]
x <- ibd_pairs(run, pairs = data.frame(a = rel$pedigree_id, b = rel$parent1_pedigree_id))
summary(ibd_lookup(x, rel$pedigree_id, rel$parent1_pedigree_id))   # each relapse vs its batch: IBD 1
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>       1       1       1       1       1       1
```

You may also want to compare the IBD between all pairs of genomes in a
run, which can be done by passing `ids` to
[`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md).
This will compute the IBD for every pair among the specified genomes,
but note that this operation has a computational cost that scales with
the square of the number of genomes (not shown here).

The relatedness of the newly acquired infections follows transmission
and you can use
[`new_infection_diversity()`](https://shaziaruybal.github.io/malariafwd/reference/new_infection_diversity.md)
to see how the mean IBD, clonal share and lineages change over time. The
below example shows these statistics by quarter (90 days) of the run.

``` r

new_infection_diversity(run, bin = 90)   # mean IBD, clonal share and lineages, by quarter
#>      win  days     n n_pairs   mean_ibd clonal_frac n_lineages
#>    <int> <int> <int>   <int>      <num>       <num>      <int>
#> 1:   180    69     9      36 0.05555556  0.05555556          7
#> 2:   270    90    64    2016 0.14273532  0.14136905         34
#> 3:   360    41    23     253 0.16558117  0.18972332         13
```

### Plotting IBD

[`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
returns the pairwise IBD.
[`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md)
gives the segment lengths in IBD, and
[`plot_ibd_pair()`](https://shaziaruybal.github.io/malariafwd/reference/plot_ibd_pair.md)
draws them along the chromosomes. Its `group` sets kinds of pair side by
side, e.g. a clonal pair (or a relapse against its origin) is shared end
to end, same-oocyst siblings show a recombination mosaic, unrelated
genomes share nothing.

``` r

tp <- ibd_truth_pairs(run)   # pairs whose true relationship the event log gives
show <- tp[cls %in% c("relapse vs its origin", "same-oocyst sibs", "distinct founders"),
           head(.SD, 2), by = cls]
plot_ibd_pair(run, show$a, show$b, group = show$cls)
```

![](anatomy_files/figure-html/unnamed-chunk-20-1.png)

Over the entire simulation, you can also plot the relatedness
distribution, which shows the IBD by ground-truth relationships
(e.g. clones, siblings, unrelated). This is useful for model validation
and understanding how well the simulation captures the expected
relatedness patterns.

``` r

# and the model-validation view: IBD by known relationships
plot_relatedness_ladder(tp)
```

![](anatomy_files/figure-html/unnamed-chunk-21-1.png)

### The ancestral recombination graph (ARG)

In the current model, there is no mutation and the simulation is
completely neutral. This means that in current model outputs every site
statistic is zero and `tskit`’s branch mode measures the genealogy
directly.

One caveat matters: SLiM forward simulations produce a genealogy where
the lineages have not coalesced and often the recorded genealogy is a
forest, i.e. each founder lineage and each import is an independent
root, so most pairs never coalesce. Branch divergence therefore does not
behave as a relatedness measure here, use
[`arg_tmrca()`](https://shaziaruybal.github.io/malariafwd/reference/arg_tmrca.md),
which reports the time to the common ancestor together with `coalesced`,
the fraction of the genome over which one exists.

`tmrca` is a depth (i.e. ticks from the older of the two genomes back to
their shared ancestor), so a relapse and the hypnozoite it activated
from give 0 no matter when in the run they occurred. The raw tskit node
time (ticks before the *end of the run*) is reported separately as
`tmrca_node_time`; it moves with sampling date rather than with
relatedness.

This is still under active development, including `tskit`/`msprime`
integrations with `sim_mutations()`/`recapitate()` and other
functionalities (see the [Roadmap and ongoing dev
work](https://shaziaruybal.github.io/malariafwd/ROADMAP.html)).

``` r

rel <- ev[event_type == "hypnozoite_activation" & parent1_pedigree_id != -1][1]
arg_summary(run)                                   # trees, edges, roots/tree, oldest root
#>    num_trees num_nodes num_edges num_samples seq_length_mb roots_min
#>        <int>     <int>     <int>       <int>         <num>     <int>
#> 1:      4124      1679     12850        1679      24.21467        33
#>    roots_median roots_max pct_trees_coalesced max_root_time
#>           <num>     <int>               <num>         <num>
#> 1:           33        33                   0           399
arg_tmrca(run, rel$pedigree_id, rel$parent1_pedigree_id)   # coalesced = 1, tmrca = 0
#>        a     b coalesced tmrca tmrca_node_time
#>    <int> <int>     <num> <num>           <num>
#> 1:   121    52         1     0             387
```

### Repeating a run exactly

A run records everything needed to repeat it. `params.tsv` holds every
parameter and the seed, and
[`load_params()`](https://shaziaruybal.github.io/malariafwd/reference/load_params.md)
reads them back as the parameter set the run was made from:

``` r

run_sim(load_params(run), seed = run$seed, outdir = tempfile())
```

With the same SLiM version (`run$slim_version`), this gives the same
`events.tsv`, `state.tsv` and `params.tsv`, and the same tree sequence
apart from its provenance record, where SLiM notes when the run was made
and how long it took. A run’s directory also holds its own copy of the
model and the arguments SLiM was given (`model.slim` and `cmdline.txt`),
so it can be repeated without R.

See
[`?run_sim`](https://shaziaruybal.github.io/malariafwd/reference/run_sim.md)
and
[`?load_params`](https://shaziaruybal.github.io/malariafwd/reference/load_params.md)
for the details.
