# Derived metrics

Here we describe the derived metrics that the package computes from the
raw output of a simulation run. The files these numbers are read from
are described in `?malariafwd-outputs`, and [Reading the
outputs](https://shaziaruybal.github.io/malariafwd/articles/anatomy.html)
works through them on the demo run. For definitions see
[`?malariafwd`](https://shaziaruybal.github.io/malariafwd/reference/malariafwd-package.md).

## Summary metrics

[`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md)
computes each of these over one window of days. By default the window is
the second half of the run (e.g. assuming the first half is ‘burn-in’)
but this can be manually edited. See
[`?summarise_run`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md)
to choose it.

| metric | definition | function and column |
|----|----|----|
| prevalence | the share of the window’s host-days on which the host has a patent blood-stage infection (`moi_active > 0`) | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `prevalence_frac` |
| complexity of infection (COI), also called multiplicity of infection (MOI) | the number of distinct patent blood-stage lineages in an infected host, as a mean and a median over the infected host-days. Polyclonality is the share of infected host-days with 2 or more | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `coi_mean`, `coi_median`, `polyclonal_frac` |
| reservoir | the mean number of hypnozoites per host per day (`hyp_reservoir_size`) | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `hypnozoites_per_host` |
| entomological inoculation rate (EIR) | infectious bites per person-year (note 2) | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `eir_per_py` |
| force of infection (FOI) | new blood-stage clones from bites and imports per person-year (note 2) | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `foi_per_py` |
| molecular force of blood-stage infection (molFOB) | every new blood-stage clone per person-year, whatever brought it: a bite, an import or a relapse (Koepfli et al. 2013; notes 2 and 3) | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `molfob_clones_per_py`, `molfob_episodes_per_py` |
| relapse rate | relapses per person-year at risk (note 4) | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `relapses_per_py_at_risk` |
| relapse fraction | relapses as a share of acquisitions, and as a share of all cases (note 5) | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `relapse_frac_acquisitions`, `relapse_frac_episodes` |
| imported share | imports as a share of the new blood-stage clones from bites and imports | [`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md): `imported_frac` |
| case reproduction number (Rc) | the mean number of secondary cases per case, by the case’s true origin (Fraser 2007; note 6) | [`rc_by_origin()`](https://shaziaruybal.github.io/malariafwd/reference/rc_by_origin.md) |
| time to first relapse | for each hypnozoite batch, the days from its establishment to its first relapse (note 7) | [`time_to_relapse()`](https://shaziaruybal.github.io/malariafwd/reference/time_to_relapse.md) |

Notes

1.  Counts are clone onsets, as in
    [`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md).
    A day after an extinction counts as a day with no parasite, so a run
    that went extinct is summarised over the same window as one that did
    not. Nothing is rounded, and a ratio with nothing to divide is `NA`.
2.  The EIR, FOI and molFOB divide by the person-years of every host:
    `N_HOSTS` × the days in the window ÷ 365. The EIR is the sum of
    `infectious_bites` over hosts and days, divided by person-years
    (section 4.1 of the [model
    description](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html)).
3.  molFOB counts the appearance of a new blood-stage clone, whatever
    its origin, which is what genotyping a cohort’s samples measures,
    because a new clone’s origin is not observable. FOI is the part of
    it the model can attribute to a bite or an import.
    `molfob_clones_per_py` counts acquisitions. `molfob_episodes_per_py`
    counts every case, so it also counts recrudescences, which are new
    cases but not new clones.
    [`force_of_infection()`](https://shaziaruybal.github.io/malariafwd/reference/force_of_infection.md)
    gives the same counts window by window; sum its `is_acquisition`
    rows to match `molfob_clones_per_py`.
4.  A host is at risk of relapse from the day after its first
    blood-stage infection or hypnozoite batch, from a bite or an import,
    to the end of the window, also after an extinction. Founder seeding
    does not start the period at risk.
5.  The two readings are equal unless the run has recrudescence. The
    share of acquisitions is the unit of the relapse-fraction
    calibration target (section 13 of the model description). Both
    readings include each host’s first case, which is not a recurrence.
6.  A secondary case is one caused through a bite or through a relapse
    of the batch a bite left. Each secondary case counts once, with 1/2
    to each parent of an outcrossed oocyst. Cases near the end of the
    run are right-censored, especially through relapses;
    [`?rc_by_origin`](https://shaziaruybal.github.io/malariafwd/reference/rc_by_origin.md)
    shows how to choose the cases counted.
7.  For an import that also brought a blood-stage infection, the batch
    is established the day after the import. A batch that empties
    without relapsing is censored on that day, and one that is still
    dormant at the end is censored at `SIM_DAYS`. See
    [`?time_to_relapse`](https://shaziaruybal.github.io/malariafwd/reference/time_to_relapse.md)
    to follow emptied batches to the end of the run instead.
8.  A relapse into a patent clone of its own lineage
    (`into_patent_lineage = 1`, section 5 of the model description) is
    called masked. `exclude_masked = TRUE` leaves masked relapses out of
    every relapse column. `NU_HYPNOZOITE_BATCH` was calibrated with
    every relapse counted, so with `exclude_masked = TRUE` the relapse
    fraction is below its calibration target.
9.  To pool several runs, sum their counts and their person-years,
    rather than averaging their rates.

## Ground-truth tables

These are read directly from the event log and the genealogy, so they
are exact, not estimated.

| quantity | definition | function |
|----|----|----|
| episode | the clones that became patent in one host on one day, named by `episode_id` (`"<human_id>:<tick>"`; note 1) | [`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md), [`episodes()`](https://shaziaruybal.github.io/malariafwd/reference/episodes.md) |
| recurrence | every episode of a host after its first (note 2) | [`recurrences()`](https://shaziaruybal.github.io/malariafwd/reference/recurrences.md) |
| pair identity by descent (IBD) | the fraction of the genome over which two genomes descend from a common ancestor, counting every shared stretch of any age and length | [`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md) |
| IBD segment | a maximal stretch over which two genomes descend from one common ancestor genome (note 3) | [`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md), `ibd_pairs(segments = TRUE)` |
| segment age | `depth`: the number of days between the segment’s common ancestor and the older of the two genomes | [`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md), `ibd_pairs(segments = TRUE)` |
| transmission link | a parent genome of an oocyst, joined to a genome that the oocyst’s products infected (note 4) | [`transmission_links()`](https://shaziaruybal.github.io/malariafwd/reference/transmission_links.md) |
| transmission chain | a connected group of transmission links (note 5) | [`transmission_links()`](https://shaziaruybal.github.io/malariafwd/reference/transmission_links.md): `chain_id`, `chain_size` |
| import class | each case’s class, by its true chain from an imported infection, in the World Health Organization’s classes (note 6) | [`classify_chain()`](https://shaziaruybal.github.io/malariafwd/reference/classify_chain.md) |
| travel-history class | the class a rule that knows only travel history would give each case, to be scored against the import class (note 7) | [`classify_travel()`](https://shaziaruybal.github.io/malariafwd/reference/classify_travel.md) |

Notes

1.  [`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md)
    gives one row per clone onset, without founder seeding.
    [`episodes()`](https://shaziaruybal.github.io/malariafwd/reference/episodes.md)
    gives the span of every clone, founders included.
2.  [`recurrences()`](https://shaziaruybal.github.io/malariafwd/reference/recurrences.md)
    pairs each clone of a recurrence with each clone of the host’s
    earlier episodes, or only with those of the latest earlier episode.
    It never pairs two clones of the same episode.
3.  Segments are cut at each chromosome junction, and pieces shorter
    than a set minimum length are left out after the cut (see
    [`?ibd_segments`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md)).
    A pair’s segments are the same whichever other genomes are passed
    with it.
4.  A link is `direct`, through a bite’s blood stage, or `liver`,
    through a relapse of the batch a bite left. Only local infections
    have an infector. Each parent of an outcrossed oocyst has weight
    1/2.
5.  Links are taken in either direction, and a recrudescence counts as
    the clone it came from. A genome with no link is in no chain.
6.  `imported` is an import, a relapse of an import’s batch, or a
    recrudescence of either. `introduced` is one link from an imported
    case, and `indigenous (from an import)` two or more.
    `indigenous (local lineage)` has no import in its chain. Both kinds
    of link count, and for an outcrossed oocyst the shorter chain
    counts.
7.  A case is `imported (recent travel)` when its host had an import
    established, as a blood-stage infection or as hypnozoites only,
    within the travel window up to the case, and
    `local (no recent travel)` otherwise.
    [`?classify_travel`](https://shaziaruybal.github.io/malariafwd/reference/classify_travel.md)
    explains how to set the window.
