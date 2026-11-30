# A representative run

This page shows what a run of a realistic size looks like, and what you
can read from it. The run has 200 hosts and 400 mosquitoes over 3 years,
a biting rate of 0.08, and 40 founder hosts carrying 10 lineages; every
other parameter keeps its default. The demo run in [Getting
started](https://shaziaruybal.github.io/malariafwd/articles/malariafwd.html)
is smaller, so that it can ship with the package, and has imports and
case management switched on, so that every kind of case occurs.

The code on this page is not run when the page is built, because it
needs SLiM (see
[`check_setup()`](https://shaziaruybal.github.io/malariafwd/reference/check_setup.md)).
One run takes under 10 seconds on a recent laptop. The figures and
numbers below come from `dev/make-doc-figures.R`, in the package’s
source repository, which runs the same settings for seeds 1 to 10.

## Running it

Use
[`vivax_params()`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md)
to set up the run. Every parameter you do not name keeps its default.

``` r

library(malariafwd)
p <- vivax_params(N_HOSTS = 200, N_MOSQ = 400, SIM_DAYS = 1095, BITING_RATE = 0.08,
                  N_FOUNDER_HOSTS = 40, N_FOUNDER_LINEAGES = 10)
```

Use
[`run_sim()`](https://shaziaruybal.github.io/malariafwd/reference/run_sim.md)
to run it.

``` r

run <- run_sim(p, seed = 1, outdir = file.path(tempdir(), "representative"))
```

To repeat it for ten seeds, use
[`run_grid()`](https://shaziaruybal.github.io/malariafwd/reference/run_grid.md),
which runs them in parallel with your `future` plan (see
[`?run_grid`](https://shaziaruybal.github.io/malariafwd/reference/run_grid.md)).

``` r

grid <- run_grid(p, seeds = 1:10, outdir_base = file.path(tempdir(), "representative-grid"))
```

## The numbers

Use
[`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md)
to get the main numbers, over the second half of the run.

``` r

summarise_run(run)
```

Over seeds 1 to 10, the means and their ranges are:

| quantity | mean | range over the seeds |
|----|----|----|
| prevalence | 0.33 | 0.24–0.47 |
| complexity of infection (COI) | 1.26 | 1.15–1.36 |
| polyclonal infections | 21% | 12–27% |
| hypnozoites per host | 1.1 | 0.7–1.7 |
| relapse fraction | 0.62 | 0.59–0.66 |
| relapses per person-year at risk | 3.0 | 2.4–3.9 |
| molecular force of blood-stage infection (molFOB), per person-year | 3.7 | 2.6–5.6 |
| force of infection (FOI), per person-year | 1.4 | 0.9–2.1 |

The means sit inside the four calibration targets in section 13 of the
[model
description](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html),
counting every relapse. [Derived
metrics](https://shaziaruybal.github.io/malariafwd/METRICS.html) defines
each number.

## What the run shows

The figure shows seed 1.

![Five panels from seed 1: one host’s lineages and hypnozoites over
time; the share of hosts in each infection state; peak COI against
relapses per host; molFOB against FOI over time; and the IBD of pairs of
each kind of
relationship.](../reference/figures/README-representative-run.png)

Five panels from seed 1: one host’s lineages and hypnozoites over time;
the share of hosts in each infection state; peak COI against relapses
per host; molFOB against FOI over time; and the IBD of pairs of each
kind of relationship.

Panel A follows one host, the host with the most relapses. Each colour
is a lineage, and its band is as tall as that lineage’s blood-stage
clones. The dashed line, on the right axis, counts the host’s
hypnozoites. The marks below show new infections (triangles) and
relapses (circles). Use
[`plot_host_trajectory()`](https://shaziaruybal.github.io/malariafwd/reference/plot_host_trajectory.md)
to draw it for any host.

``` r

ev <- load_events(run)
host <- ev[event_type == "hypnozoite_activation", .N, by = human_id][order(-N), human_id[1]]
plot_host_trajectory(run, host)
```

Panel B shows the share of hosts in each infection state over time. The
teal band is the hosts with hypnozoites only, a reservoir that blood
surveys cannot detect. Use
[`plot_host_state_prevalence()`](https://shaziaruybal.github.io/malariafwd/reference/plot_host_state_prevalence.md)
to draw it.

``` r

plot_host_state_prevalence(run)
```

Panel C shows each infected host’s peak COI against the number of
relapses it had. It is drawn with ggplot2 from these two tables:

``` r

st <- load_state(run)
peak <- st[, .(peak_coi = max(moi_active)), by = .(human_id = entity_id)][peak_coi >= 1]
relapses <- ev[event_type == "hypnozoite_activation", .(relapses = .N), by = human_id]
```

Panel D compares molFOB, the new blood-stage clones per person-year with
relapses included, with FOI, the new clones from bites and imports only:
3.7 against 1.4 (means over the ten seeds). About three in five new
clones are relapses, and the gap widens through the run as the reservoir
grows. A method that counts every new episode as a new infection
overestimates transmission by this gap. Use
[`plot_force_of_infection()`](https://shaziaruybal.github.io/malariafwd/reference/plot_force_of_infection.md)
to draw it.

``` r

plot_force_of_infection(run)
```

Panel E shows the identity by descent (IBD) of pairs of each kind of
relationship, as the share of pairs in each band of relatedness. Most
kinds have a single value, while the products of one oocyst spread out,
in two groups around 0.6 and 0.2 of the genome. Use
[`plot_relatedness_ladder()`](https://shaziaruybal.github.io/malariafwd/reference/plot_relatedness_ladder.md)
to draw it; it needs Python with tskit.

``` r

plot_relatedness_ladder(run, style = "bars")
```

## Relatedness along the genome

The next figure shows ground-truth IBD along the 14 PvP01 chromosomes,
for three pairs. A relapse is clonal to the hypnozoite it came from (IBD
1.00). Two products of one oocyst share a mosaic with visible crossover
breakpoints, a third of the genome on average when the parents are
unrelated. Distinct founders share nothing. For each kind, the figure
shows the pair whose IBD is nearest the mean for that kind in the run.

![Shared IBD segments along the 14 PvP01 chromosomes for three pairs: a
relapse and its hypnozoite, two products of one oocyst, and two distinct
founders.](../reference/figures/README-ibd-karyotype.png)

Shared IBD segments along the 14 PvP01 chromosomes for three pairs: a
relapse and its hypnozoite, two products of one oocyst, and two distinct
founders.

Use
[`ibd_truth_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_truth_pairs.md)
to list pairs of known relationship, and
[`plot_ibd_pair()`](https://shaziaruybal.github.io/malariafwd/reference/plot_ibd_pair.md)
to draw them.

``` r

tp <- ibd_truth_pairs(run)
pick <- tp[cls %in% c("relapse vs its origin", "same-oocyst sibs", "distinct founders"),
           .SD[1], by = cls]
plot_ibd_pair(run, pick$a, pick$b, labels = sprintf("%s\nIBD %.2f", pick$cls, pick$ibd))
```

At this transmission level outcrossing is uncommon: over the second half
of the run 10.8% of uptakes are recombinant (6.4–14.2% over the ten
seeds). So mosaics like the one in the middle panel are the exception,
and most pairs have an IBD of 0 or 1. This is a result of the model, not
of the plot, and it is also why relapses are hard to tell apart
genetically in low-transmission settings.

## What surveillance sees

The same settings, run again with relapses detected less often than
primary infections, as they often are because relapses are often
subpatent:

``` r

pd <- vivax_params(N_HOSTS = 200, N_MOSQ = 400, SIM_DAYS = 1095, BITING_RATE = 0.08,
                   N_FOUNDER_HOSTS = 40, N_FOUNDER_LINEAGES = 10,
                   P_DETECT_PRIMARY = 0.6, P_DETECT_RELAPSE = 0.15)
drun <- run_sim(pd, seed = 1, outdir = file.path(tempdir(), "representative-detection"))
```

Panel A shows the true blood-stage episodes against the detected ones,
and panel B the share of relapses and reinfections among each, over the
second half of the run.

![Two panels: true against detected blood-stage episodes over time, and
the share of relapses and reinfections among true and detected
cases.](../reference/figures/README-detection.png)

Two panels: true against detected blood-stage episodes over time, and
the share of relapses and reinfections among true and detected cases.

Detection does not thin all cases equally; it changes their mix. The
true cases are 62% relapses and 38% reinfections (58–67% relapses over
the ten seeds), while the detected ones are 28% relapses and 72%
reinfections (25–35%). Any method that infers transmission from the
detected mix of origins, including the case reproduction number (Rc)
estimated from case counts, inherits this bias. Use
[`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md)
to compare the two: it gives each case’s true origin and whether it was
detected. For seed 1, the relapse shares are 0.64 of all cases and 0.26
of detected ones.

``` r

cs <- classify_cases(drun)[tick > 548 & origin %in% c("relapse", "local reinfection")]
cs[, .(cases = c("all", "detected"),
       relapse_share = c(mean(origin == "relapse"), mean(origin[detected == 1] == "relapse")))]
```

## Next steps

[Reading the
outputs](https://shaziaruybal.github.io/malariafwd/articles/anatomy.html)
explains each file a run writes, and [Choosing
parameters](https://shaziaruybal.github.io/malariafwd/articles/parameters.html)
the parameters to set for your own scenario.
