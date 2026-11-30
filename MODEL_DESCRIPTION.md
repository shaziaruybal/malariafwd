# Model description

A forward, individual-based, genotype-resolved simulator of *Plasmodium
vivax* transmission with an explicit hypnozoite reservoir, implemented
in SLiM 5 (Eidos) with tskit tree-sequence recording and an R interface.

Engine: `inst/slim/malariafwd_vivax.slim`.

This page describes what the model does: its hosts, mosquitoes and
parasite genomes, the events of each day, and the assumptions behind
them. Sections
[2](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_2-scale-and-the-tick-cycle)
to
[9a](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_9a-recurrence-and-persistence-relapse-reinfection-recrudescence)
describe the model, sections
[10](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_10-parameters)
and
[14](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_14-outputs-and-cost)
are reference tables of the parameters and the outputs, [section
11](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_11-assumptions-and-simplifications)
lists the assumptions, and [section
13](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_13-calibration-status)
gives the calibration. The terms and abbreviations used here, such as
the complexity of infection (COI), the molecular force of blood-stage
infection (molFOB), identity by descent (IBD) and ν, are defined in the
glossary ([section
16](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_16-glossary)).

The model represents three causes of recurrence: relapse, reinfection
and recrudescence ([section
9a](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_9a-recurrence-and-persistence-relapse-reinfection-recrudescence)).
Treatment is off by default, and a recrudescence needs a treatment to
fail, so in a default run every recurrence is a relapse or a
reinfection.

The reasons for each choice are in [design
decisions](https://shaziaruybal.github.io/malariafwd/DECISIONS.html) and
referred here as D#, how the model is checked is in
[validation](https://shaziaruybal.github.io/malariafwd/VALIDATION.html),
the definition of each number a run gives is in [derived
metrics](https://shaziaruybal.github.io/malariafwd/METRICS.html), and
what is planned is in the
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html).

![Model structure](reference/figures/model-structure.svg)

Model structure

------------------------------------------------------------------------

## 1. What the model is for

Each SLiM individual is one parasite genome; hosts and mosquitoes are
the “subpopulations” that hold them. The genealogy of every genome is
recorded as a tree sequence, making the ancestral recombination graph
(ARG) accessible so IBD is read from it rather than inferred from
markers. Marker genotypes can also be simulated on that genealogy, with
the truth behind every call ([section
14.4](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_144-genotype-data)).

The model combines this genotype resolution with a hypnozoite reservoir.
It is built to ask what genetic data can recover about vivax recurrence,
and where that fails: telling relapse from reinfection, the value of
more sequencing, the dynamics of the reservoir under control,
importation and resurgence.

It is not a tool for predicting case counts, fitting incidence time
series or costing interventions. Population-level vivax models (for
example White et al. 2014, 2016; Mehra et al. 2024a; Champagne et
al. 2022) and the individual-based model of White et al. (2018) are
better suited to those purposes ([section
12](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_12-relationship-to-existing-models)).

### 1.1 A representative run

A run with 10 seeds with the default settings at 200 hosts and 400
mosquitoes over 3 years (`BITING_RATE` 0.08, and 40 founder hosts
carrying 10 lineages) results in the following epidemiological metrics
(assuming the first half of the run is burn-in):

| quantity                         | mean | range over the seeds |
|----------------------------------|------|----------------------|
| prevalence                       | 0.33 | 0.24–0.47            |
| COI                              | 1.26 | 1.15–1.36            |
| polyclonal infections            | 21%  | 12–27%               |
| hypnozoites per host             | 1.1  | 0.7–1.7              |
| relapse fraction                 | 0.62 | 0.59–0.66            |
| relapses per person-year at risk | 3.0  | 2.4–3.9              |

The means sit inside the four calibration targets of [section
13](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_13-calibration-status),
counting every relapse. About three in five new blood-stage clones are
relapses: molFOB is 3.7 new clones per person-year, against a molecular
force of infection (FOI), from bites and imports only, of 1.4. When
relapses are detected less often than primary infections, the detected
cases are mostly reinfections: 28% relapses, against 62% among the true
cases. [A representative
run](https://shaziaruybal.github.io/malariafwd/articles/representative-run.html)
shows the outputs of this run, including figures and associated code.
`dev/make-doc-figures.R`, in the package’s source repository, makes the
figures and writes these numbers to
`man/figures/representative-run.tsv`.

------------------------------------------------------------------------

## 2. Scale and the tick cycle

Time advances in daily ticks. For more details on SLiM ticks, see the
[SLiM documentation](https://github.com/MesserLab/SLiM). Each tick runs
in this order:

| phase | what happens |
|----|----|
| `reproduction()` | hypnozoite activation (relapses) decided and seeded; cloning the second compartment of an import that arrived on the previous tick; biting, with human→mosquito uptake and meiosis and mosquito→human inoculation; recrudescences |
| `early()` | hypnozoite cleanup (cleared batches killed); the subpatent clones that recrudesced retired; the treatment courses that are due given; blood-stage clearance; mosquito death and replacement; an MDA round on `MDA_TICK`; importation |
| `late()` | `state.tsv` logging; the tree sequence at the end of the run |

Seasonality and vector control are not steps of their own: they scale
the biting rate in the bite loop, and seasonality also scales the import
rate ([section
4](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_4-mosquitoes)).
Imports arrive in `early()`, because `reproduction()` does not run on a
day with no parasite (D38).

A run ends at `SIM_DAYS`, or earlier if it goes extinct: no parasite is
left in any host or mosquito, hypnozoites included, and no import is
still to come. A founder-free run (`N_FOUNDER_HOSTS = 0`) whose imports
all fail to establish an infection never starts. Both kinds of run still
write their outputs, and `params.tsv` records the outcome as an
`EXTINCT_TICK` or a `NEVER_STARTED` row. The functions that summarise a
window of a run count the days after an extinction as days with no
parasite (D49). See
[`?load_run`](https://shaziaruybal.github.io/malariafwd/reference/load_run.md)
for the details, and D5 for the reasons.

A hypnozoite batch that runs out during the day is removed the same day,
so it cannot relapse after it has run out. A batch emptied by radical
cure or mass drug administration (MDA) is removed the next day, and
cannot relapse in between.

Population sizes are fixed: `N_HOSTS` humans, `N_MOSQ` mosquitoes. A
mosquito that dies is replaced by a susceptible one, so vector density
is constant and there is no larval or density-dependent vector ecology.

### 2.1 Tick pseudocode

    for each tick t:

      reproduction():
        # --- relapse ---
        for each host h, for each dormant batch b in h:
            if latency_stage(b) > 0:                                        # K_LATENCY > 0
                batch_count(b) <- batch_count(b) - Binomial(batch_count(b), mu)   # latent death
                if batch_count(b) == 0:  retire b
                else if runif(1) < DELTA_LATENCY:  latency_stage(b) <- latency_stage(b) - 1
                continue        # no activation while latent, nor on the day b leaves latency
            n_act ~ Binomial(batch_count(b), alpha_eff)                     # activation
            n_die ~ Binomial(batch_count(b) - n_act, mu / (1 - alpha_eff))  # competing death
            batch_count(b) <- batch_count(b) - n_act - n_die
            if n_act > 0:  start ONE blood-stage clone, a copy of b     # IBD = 1 to origin
            if batch_count(b) == 0:  retire b

        # --- second compartment of an import that arrived on the PREVIOUS tick ---
        for each queued import primary still alive:
            clone its hypnozoite batch from it               # IBD 1; see importation below

        # --- biting ---
        for each mosquito m:
            if runif(1) >= biting_rate_eff(t):  continue
            h <- a uniformly chosen host
            products <- draw from m's products past the EIP   # n ~ ZT(LAMBDA_SPOROZOITES)
            if m infectious and blood_stage_lineages(h) < MAX_MOI:   # patent, subpatent, or gained today
                if runif(1) < P_TRANS_VH:
                    inoculate h with the products            # ONE Geom(nu) batch, split over them
            if h infectious and runif(1) < P_TRANS_HV:            # by a clone it held before today
                if active_lineages(m) < MAX_LINEAGES_PER_MOSQ:
                    m takes up from h                        # n ~ ZT(LAMBDA_OOCYSTS) meioses

        # --- recrudescence ---
        for each suppressed clone whose delay has run out:
            start ONE blood-stage clone, a copy of it   # IBD = 1 to the suppressed clone, which retires

      early():
        kill every dormant batch with batch_count == 0        # cleanup, same tick
        retire each subpatent clone that recrudesced this tick
        give each treatment course that is due                # before natural clearance
        for each active blood-stage lineage:
            if runif(1) < P_BLOOD_CLEAR:  clear it
        kill mosquitoes w.p. MU_MOSQ; replace each as susceptible
        if t == MDA_TICK:  give a course to each host w.p. MDA_COVERAGE   # subpatent clones too

        # --- importation ---
        n_imp <- (N_IMPORTS if t == IMPORT_TICK)
                 + (N_IMPORTS_PER_TICK + Poisson(import_rate_eff(t)) if IMPORT_START <= t < IMPORT_END)
            # import_rate_eff(t): IMPORT_RATE_PER_TICK times the seasonal factor that
            # biting_rate_eff(t) applies to BITING_RATE (not its vector-control factor), and
            # IMPORT_RATE_BOOST from the trigger
        pick min(n_imp, N_HOSTS) distinct hosts uniformly at random      # at most one import per host
        a host already carrying MAX_MOI blood-stage lineages takes none  # vh_inoculation_import_no_take
        for each other host: roll primary and batch as a bite does, and if either takes, create an
            unrelated genome and move it in (vh_inoculation_import_no_take if neither)
        queue the hypnozoite batch of each import that took both, to be cloned next tick

      late():
        write state.tsv                                       # and the tree sequence at the end

An import that brings both a blood-stage infection and hypnozoites gets
its batch the day after it arrives, as a copy of the imported genome
(D38).

------------------------------------------------------------------------

## 3. Human hosts

Hosts carry a set of parasite lineages and are summarised by four states
(panel A of the model structure figure at the top of this page):

| state | meaning                             |
|-------|-------------------------------------|
| S₀    | uninfected, no reservoir            |
| I₀    | blood-stage infection, no reservoir |
| S_(L) | hypnozoites only                    |
| I_(L) | blood stage and hypnozoites         |

**No liver-stage delay.** The blood stage begins at inoculation, so
hosts have no exposed (incubating) state. In reality liver-stage
development takes about 9 days (assumption 2, [section
11](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_11-assumptions-and-simplifications);
see the
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html)).

**No immunity.** There is no acquired immunity of any kind (blood-stage,
anti-parasite, pre-erythrocytic or transmission-blocking), and no age
structure. Immunity would confound the genetic signals the model is
built to measure, and the parameters of vivax immunity are poorly
identified. This is the largest simplification in the model (assumption
1, [section
11](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_11-assumptions-and-simplifications)).
Immunity specific to a lineage, and immunity that grows with exposure,
are on the
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html).

**Blood-stage duration** is geometric: each patent clone clears
independently each day with probability

    P_BLOOD_CLEAR = 1 / MEAN_BLOOD_STAGE_DURATION     # = 0.01667 at 60 days: mean duration 60 days

This is White et al. (2014)’s clearance rate r = 1/60 per day, used as a
daily probability.

There is no age ceiling: an untreated clone ends only by this daily
draw. Clearance is per clone, so a polyclonal host loses its clones one
at a time rather than all at once. A clone cannot clear on the day its
blood stage began, and a subpatent clone makes no draw ([section
9a](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_9a-recurrence-and-persistence-relapse-reinfection-recrudescence)).

**Superinfection** is limited by `MAX_MOI` (20 by default; 1 means no
superinfection). A host that already carries `MAX_MOI` blood-stage
lineages, patent or subpatent, takes no new bite or import, so it gains
no new hypnozoites either. This holds whether or not those lineages are
infectious, and the count includes the clones the host gained earlier
the same day. Relapses are not limited, a bite that delivers several
genotypes is admitted whole, and a founder host can carry a copy of
another founder’s genome (D40), so COI can exceed `MAX_MOI`. The default
is 20 (D10).

------------------------------------------------------------------------

## 4. Mosquitoes

Standard S_(v) → E_(v) → I_(v), with:

- **Biting:** `BITING_RATE` (0.1) is the daily probability that one
  mosquito bites. Bites per human per day are
  `BITING_RATE × N_MOSQ / N_HOSTS`, the Ross–Macdonald `ma`; compare
  this, not `BITING_RATE`, with published biting rates (see the
  [Choosing parameters
  vignette](https://shaziaruybal.github.io/malariafwd/articles/parameters.html)).
- **Transmission probabilities:** `P_TRANS_VH` = 0.5 (`b`, bite infects
  human), `P_TRANS_HV` = 0.5 (`c`, mosquito infected by biting an
  infected human).
- **Lifespan:** geometric, mean `MOSQ_LIFESPAN` = 10 days (daily death
  probability 1/10).
- **Extrinsic incubation period (EIP):** fixed at `EIP_DAYS` = 10 days,
  neither temperature-dependent nor distributed.
- **Carrying capacity:** `MAX_LINEAGES_PER_MOSQ` = 20 lineages: a
  mosquito carrying 20 lineages takes up no more. There is no fitness
  cost of burden: mortality and transmissibility do not change with
  parasite load.

A mosquito’s death removes all the parasites it carries, so each
mosquito is a bottleneck for transmission. Every mosquito starts
uninfected: the founders are hosts ([section
3](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_3-human-hosts)).

### 4.1 Mapping to Ross–Macdonald quantities

    m  = N_MOSQ / N_HOSTS                      # vector-to-host ratio
    a  = BITING_RATE                           # per-mosquito daily biting probability
    ma = BITING_RATE * N_MOSQ / N_HOSTS        # bites per human per day
    s  = fraction of mosquitoes with >= 1 transmissible (post-EIP) brood
    EIR = ma * s * 365                         # infectious bites per person-year
    MU_MOSQ = 1 / MOSQ_LIFESPAN                # daily mosquito mortality

The entomological inoculation rate (EIR) is a result of the model, not a
parameter. `infectious_bites` in `state.tsv` counts the bites a host
received each day from a mosquito carrying a product past the EIP,
whatever the bite then did ([section
14.2](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_142-statetsv-data-dictionary)).
The EIR is their sum over hosts and days divided by person-years, and
[`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md)
reports it as `eir_per_py`. The formula above, with `s` read from
`state.tsv` as the share of mosquitoes with `n_transmissible > 0`, gives
only about 1 − 1/`MOSQ_LIFESPAN` of it (about 0.9 at the default of 10
days), because `state.tsv` records the mosquitoes after the day’s
deaths. The formula also assumes a constant biting rate, so with
seasonality, vector control or a resurgence boost its error can go
either way. Use the count.

**Seasonality** modulates the biting probability:

    biting_rate_eff(t) = BITING_RATE * (1 + SEASONAL_AMP * cos(2*pi*(t - SEASONAL_PHASE)/365))

clamped at 0 or more, with `SEASONAL_PHASE` the day of the year on which
biting peaks (D36). `SEASONAL_AMP` is 0 or more, and 0 means no
seasonality. An amplitude of about 0.85 gives strong annual peaks, with
biting between about 0.15 and 1.85 times its mean.

`ma` depends on the ratio `N_MOSQ / N_HOSTS`, so scaling hosts and
mosquitoes together leaves it unchanged, while changing one without the
other changes transmission. Even at a fixed ratio, prevalence and COI
depend on the population size, through the numbers of founders and
imports and through chance fade-out, which is stronger in a small
population. A biting rate calibrated at 150 hosts need not transfer to
400 hosts, so calibrate at the scale you intend to publish.

------------------------------------------------------------------------

## 5. The hypnozoite reservoir

The reservoir follows the batch model of White et al. (2014).

- Each transmitted genotype causes a primary blood-stage infection with
  probability `P_PRIMARY` (1 by default, as in White’s base model), and
  independently leaves hypnozoites.
- **Batch size** is geometric with mean `NU_HYPNOZOITE_BATCH` (ν), 3 by
  default ([section
  13](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_13-calibration-status)).
  The batch is drawn once per bite and split evenly across the genotypes
  the bite delivers, as in White’s per-bite parameterisation ([section
  12](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_12-relationship-to-existing-models)).
  A genotype can have a primary infection, a hypnozoite batch, both or
  neither.
- **Founder hosts** are seeded with a blood-stage clone and no batch: a
  founder carries hypnozoites only once a bite or an import gives it a
  batch.
- **Activation:** each hypnozoite activates at `ALPHA_ACTIVATE` = 1/170
  per day, an average carriage of about 170 days (Mehra et al. 2024b, as
  Mehra & Taylor 2026 use it; White et al. 2014 estimate 1/332). An
  activation produces one blood-stage clone, however many hypnozoites of
  the batch activated that day.
- **Death:** `MU_HYPNOZOITE` = 1/442 per day (as in Mehra et al. 2024a,
  who credit White et al. 2014, whose table gives 1/425), competing with
  activation.
- **Latency:** `K_LATENCY` = 0 (tropical) or 2 (temperate), with
  `DELTA_LATENCY` = 1/100 governing progression when enabled; latent
  hypnozoites die at `MU_HYPNOZOITE` too, as in White et al. 2014.
- **No age ceiling:** a batch empties only by activation and death, as
  in White et al. (2014), so the long late-relapse tail survives;
  `MU_HYPNOZOITE` must be above 0 so every batch ends.

**A relapse is a clone of the hypnozoite it came from**, so its IBD to
that hypnozoite is exactly 1. Compared with the host’s previous observed
infection it can be clonal, a sibling, a half-sibling or unrelated,
which is what makes relapse identifiability worth studying. These
different genetic relationships will arise dynamically based on the
epidemiology, i.e. outcrossing and inbreeding/selfing rates.

**Masked relapses.** A relapse can start while a patent clone of its own
lineage is still in the host, most often the primary from the same bite
or an earlier relapse of the same batch. At the defaults about 80% of
relapses do. Such a relapse is logged, counted and detected like any
other, but a real observer would see only the infection already there,
not a recurrence. We call it a masked relapse: its
`hypnozoite_activation` row has `into_patent_lineage = 1` ([section
14.1](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_141-eventstsv-data-dictionary)),
and `exclude_masked = TRUE` leaves it out of
[`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md),
[`relapse_fraction()`](https://shaziaruybal.github.io/malariafwd/reference/relapse_fraction.md)
and
[`force_of_infection()`](https://shaziaruybal.github.io/malariafwd/reference/force_of_infection.md).
Only clones that began on earlier days count, so two batches of one
lineage that reactivate on the same day, with no earlier clone of that
lineage in the host, are both 0.

**Relapses carry blood-stage genotypes.** At the default
`P_PRIMARY = 1`, a bite’s hypnozoites are clones of the genotypes it
delivers to the blood, so a relapse can only carry a genotype the host’s
blood carried after that bite (assumption 5, [section
11](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_11-assumptions-and-simplifications)).
A bite that delivers several genotypes leaves hypnozoites of each, so a
relapse can still differ from the clone it follows without a second
bite. See the
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html) for
some future developments related to hypnozoite dynamics.

### 5.1 Formal specification

**Batch size.** `N ~ Geometric(ν)` on the non-negative integers:

    P(N = n) = 1/(1 + nu) * (nu / (1 + nu))^n ,    n = 0, 1, 2, ...      E[N] = nu

So some bites leave no hypnozoites at all: `P(N = 0) = 1/(1 + ν)`, which
is 25.0% at ν = 3, 16.7% at ν = 5 and 11.1% at ν = 8.

**Activation and death are competing risks**, applied daily, per
hypnozoite, with activation drawn first and death drawn from the
survivors, so that each day a hypnozoite activates with probability
alpha and dies with probability mu:

    n_act ~ Binomial(batch_count, alpha)
    n_die ~ Binomial(batch_count - n_act, mu / (1 - alpha))

A hypnozoite’s fate is therefore settled after a geometric time, with

    P(activate rather than die) = alpha / (alpha + mu)
    E[time to either event]     = 1 / (alpha + mu)

At the defaults `ALPHA_ACTIVATE` = 1/170 and `MU_HYPNOZOITE` = 1/442:

| quantity                                         | value         |
|--------------------------------------------------|---------------|
| α + μ                                            | 0.008145 /day |
| P(activate rather than die)                      | 0.722         |
| mean time to activation or death                 | 122.8 days    |
| expected relapsing hypnozoites per bite at ν = 3 | 2.17          |
| …at ν = 5                                        | 3.61          |
| …at ν = 8                                        | 5.78          |

**Relapses and hypnozoites.** Hypnozoites of one batch that activate on
the same day give one relapse, a single blood-stage clone, because they
are clonal. So a bite at the default ν = 3 gives fewer relapses than its
2.17 relapsing hypnozoites, and a larger batch gives proportionally
fewer relapses per hypnozoite. This is why the relapse rate is not
linear in ν.

**Temperate latency.** With `K_LATENCY = k > 0`, a new batch must pass
`k` latency stages before its hypnozoites can activate, producing the
long-latency phenotype (D25). Each day every latent hypnozoite dies with
probability μ, as in White et al. (2014), and then the batch moves on to
the next stage with probability δ = `DELTA_LATENCY`. The batch moves
through latency as one unit, as White et al. also track latency per
infection. A hypnozoite therefore survives each stage with probability
δ(1 − μ) / (1 − (1 − δ)(1 − μ)), close to δ / (δ + μ), and

    P(relapse) = [δ(1 − μ) / (1 − (1 − δ)(1 − μ))]^k × α / (α + μ)

which is 0.480 at `K_LATENCY = 2`, `DELTA_LATENCY = 1/100` and the
shipped α, μ, against 0.722 without latency. Without deaths a batch
would stay latent k / δ days on average (200 at k = 2). Because latent
hypnozoites die, survival favours the batches that move through latency
quickly: a hypnozoite that leaves latency alive, as every relapse must,
has been latent k / (1 − (1 − δ)(1 − μ)) days on average, 163 at k = 2,
δ = 1/100 and the shipped μ. Its relapse follows 1 / (α + μ) days later
on average, so about 286 days after the bite at k = 2. A batch does not
activate on the day it leaves latency. `K_LATENCY = 0` (tropical) makes
activation immediately eligible.

**Resurgence boosts.** From `RESURGENCE_TRIGGER_TICK` the α and ν of the
draws above are replaced by their boosted values, `alpha_eff` and
`nu_eff` ([resurgence
boosts](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#resurgence-boosts),
section 9).

------------------------------------------------------------------------

## 6. The mosquito stage: uptake, meiosis, sporozoites

This is where the genetics are generated.

**Uptake.** A successful blood meal forms
`n ~ zero-truncated Poisson(LAMBDA_OOCYSTS)` oocysts, or a
zero-truncated negative binomial with variance λ + λ²/K if
`K_OOCYSTS > 0`, since oocyst counts in vivax membrane feeding are
overdispersed (Miura et al. 2020). Each oocyst is an independent meiosis
with its own `oocyst_id`, and the oocysts from one meal, its brood,
share a `brood_id`.

λ is the rate before zero-truncation, not the mean count. Removing the
zeros raises the mean: λ = 1 gives a mean of 1.58 and λ = 2 a mean of
2.31, and with K = 1, λ = 2 gives 3.0. Use
[`uptake_moments()`](https://shaziaruybal.github.io/malariafwd/reference/uptake_moments.md)
and
[`uptake_calibrate()`](https://shaziaruybal.github.io/malariafwd/reference/uptake_calibrate.md)
to convert between a published mean and λ. The zeros are removed rather
than added because `P_TRANS_HV` already decides whether uptake happens,
so allowing zero oocysts would count a failure twice.

**Gamete draw.** Each oocyst draws two gametes independently and
uniformly from the host’s gametocyte pool. Whether the oocyst is selfed
or outcrossed follows from whether the two share a lineage; it is not
drawn separately. This reproduces P(outcross) = 1 − Σpᵢ² as a marginal
*and* gives the correct pairing P(i,j) ∝ pᵢpⱼ (Wong et al. 2018);
rolling outcrossing first and then picking two distinct lineages would
give the marginal but not the pairing.

**Meiosis.** An outcrossed oocyst yields a full tetrad, four products of
four-strand meiosis on each chromosome ([section
6.2](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_62-tetrad-genetics-and-the-expected-ibd-ladder),
D14). On the full 14-chromosome map no product is a copy of a parent.
With a `CHROMOSOMES` subset or a small `RECOMB_RATE`, a product with no
crossover is a copy of its parent and keeps that parent’s lineage. A
selfed oocyst yields four identical products, stored as one object with
`spz_weight = 4` and counted four times when a bite draws sporozoites.

**Gametocytes.** A blood-stage infection is transmissible only from
`GAMETOCYTE_DELAY` days after it starts, and only if it carries
gametocytes. Carriage is drawn once per blood-stage clone, with
probability `P_GAMETOCYTE`, and holds for the clone’s life: a clone that
draws no gametocytes never becomes transmissible. At the defaults, 0
days and 1, there is no delay and every clone carries gametocytes. Vivax
gametocytes appear at or near symptom onset, rather than after about 10
to 12 days as in falciparum (Bousema & Drakeley 2011; Koepfli et
al. 2021), so a realistic setting is a short delay and high carriage,
such as `GAMETOCYTE_DELAY = 3` and `P_GAMETOCYTE = 0.9`: nine clones in
ten become transmissible, three days after they begin, and the tenth
never does.

**Inoculation.** A bite draws `n ~ ZT(LAMBDA_SPOROZOITES)` products from
everything past the EIP, weighted by `spz_weight`, and keeps one genome
per distinct lineage drawn. `ZT` is zero-truncated: the count is drawn
conditional on being at least 1, so a bite that transmits always
delivers at least one product ([section
6.1](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_61-the-zero-truncated-count-distributions)).

`LAMBDA_SPOROZOITES` is 2 by default, so a bite draws 2.31 products on
average and delivers several genotypes whenever it draws more than one
of the lineages the mosquito carries. The table in [section
13](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_13-calibration-status)
gives the share of bites that do, at each ν of the calibration. At 0,
every bite delivers exactly one genotype, whatever the mosquito carries.
No study has measured how many genotypes a natural bite delivers, so
treat this default as an assumption and test it (S1, [sensitivity
analysis
considerations](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#sensitivity-analysis-considerations)).

### 6.1 The zero-truncated count distributions

Both λ parameters are drawn the same way, with `k` set by `K_OOCYSTS`
for oocysts and 0 for sporozoites:

    lambda <= 0           -> exactly 1
    k <= 0                -> X ~ ZT-Poisson(lambda)                  (the default)
    k >  0                -> X ~ ZT-NegBinomial, i.e. Poisson(Gamma(lambda, k)) rejected until > 0

ZT-Poisson pmf and realised mean:

    P(X = x | X > 0) = lambda^x * exp(-lambda) / (x! * (1 - exp(-lambda))) ,   x = 1, 2, ...
    E[X | X > 0]     = lambda / (1 - exp(-lambda))

| λ   | realised mean |
|-----|---------------|
| 1   | 1.582         |
| 2   | 2.313         |
| 3   | 3.157         |
| 4   | 4.075         |
| 5   | 5.034         |

The negative-binomial case has `var = λ + λ²/K`, so Poisson is the
`K → ∞` limit and the NB option is a strict superset. Use
`uptake_moments(lambda, k)` to see what a setting produces and
`uptake_calibrate(mean, var)` to invert a literature target.

The zeros in a membrane-feeding dataset are already represented by
`P_TRANS_HV` ([section
6](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_6-the-mosquito-stage-uptake-meiosis-sporozoites)),
and the variation in gametocytaemia between donors follows from the
model, so `K_OOCYSTS` stands only for the overdispersion that remains
within one feed.

### 6.2 Tetrad genetics and the expected IBD ladder

Every oocyst produces four meiotic products, one tetrad. A selfed oocyst
gives four copies of its one parent. An outcrossed oocyst gives four
mosaics of its two parents, and each chromosome is built in three steps:

1.  **Crossovers.** The two parental copies of the chromosome pair up as
    a bivalent, four chromatids in all, two from each parent. Crossovers
    fall along it at Poisson points, at twice the per-product map
    length: a crossover changes only two of the four chromatids, so the
    bivalent needs twice the rate to leave each product the documented
    map length.
2.  **Exchange.** Each crossover joins one chromatid of each parent,
    drawn at random, and is reciprocal: the two swap everything beyond
    that point. So at every position two of the four products carry one
    parent’s allele and two carry the other’s (2:2 segregation).
3.  **Segregation.** Meiosis I keeps together the two chromatids that
    carry the same parent at the chromosome’s centromere, and sends the
    other two to the other cell; meiosis II then separates each pair
    into single products. The two products that travelled together
    through meiosis I are sisters, so each tetrad holds two pairs of
    sisters. Centromere positions are those of the PvP01 annotation
    (`PVP01_CEN01`–`PVP01_CEN14`, Sanger/GeneDB, released with Auburn et
    al. 2016).

The 14 chromosomes go through this independently of one another, so they
assort independently, and every product carries the documented 17.9
Morgans of within-chromosome crossovers.

Expected IBD, used throughout as a validation ladder:

| pair | expected IBD | note |
|----|----|----|
| a lineage with itself / a clone | 1.000 | verified exact |
| a relapse and the hypnozoite it came from | 1.000 | verified exact |
| any two products of one oocyst | 1/3 on average | for unrelated parents; 1/3 + 2f/3 when the parents share a fraction f |
| meiosis II sisters (2 of the 6 pairs) | about 0.60 | the same parent at every centromere |
| the other pairs of one oocyst (4 of 6) | about 0.20 | opposite parents at every centromere |
| full siblings (same two parents, different oocysts) | 1/2 |  |
| half siblings (one parent shared) | 1/4 |  |
| unrelated founders | 0 | independent roots |

With all 14 chromosomes and unrelated parents the same-oocyst
distribution is bimodal: sisters around 0.60 and the other pairs around
0.20 (overall sd about 0.20, 5–95% about 0.12–0.67). The two modes come
from step 3. Which parent’s centromere goes to which cell is drawn
afresh for every chromosome, but the split of the four products into two
pairs is the same throughout, so a sister pair carries the same parent
at every centromere and each of the other four pairs carries opposite
parents at every centromere. A pair’s sharing is therefore correlated
along the genome instead of averaging out. Dealing the chromatids afresh
on each chromosome, as in Wong et al. (2018), removes that correlation
and makes every pair look alike, around 1/3 (sd about 0.08). On the full
map no pair shares nothing; on a single chromosome the distribution is
far wider.

Sequenced meioses show this pairing. Nkhoma et al. (2020) sequenced P.
falciparum infections cell by cell and captured a complete tetrad, the
four products of one meiosis (their Figure 6). Read against the 3D7
centromere annotation, its products form two pairs that carry the same
parent at all 13 centromeres that can be read, and its sisters share
0.67 of the genome and the other pairs 0.17. In the paper’s other
sibling groups (its Data S3), six more pairs of cells carry the same
parent at every centromere that can be read. These readings are ours,
from the published figures (D14). The same tetrad also shows two tracts
of gene conversion, 872 bp at the right end of chromosome 2 and 181 kb
at the left end of chromosome 4, which the model leaves out (assumption
19).

### 6.3 Recombination

    within-chromosome crossover rate:  7.4e-7 per bp   (13.5 kb/cM; euchromatic core rate)
    at each of the 13 chromosome junctions:  r = 0.5   (independent assortment)

The 14 chromosomes are simulated as one linkage group, and each product
assorts the chromosomes independently at meiosis I, so it has exactly
`r = 0.5` across each junction. For every IBD quantity the package
reports, this is equivalent to simulating the chromosomes separately,
and it keeps one `.trees` file (D15). In the tree sequence a shared
stretch can continue across a junction, when both genomes carry the same
parent on both sides of it; the IBD functions cut every segment at the
junctions (D18), and code that reads tskit’s segments directly must do
the same, with
[`chrom_map()`](https://shaziaruybal.github.io/malariafwd/reference/chrom_map.md).

------------------------------------------------------------------------

## 7. Genome and genetics

- **PvP01 reference** (Auburn et al. 2016; GCA_900093555), 14 nuclear
  chromosomes.
- Implemented as one linkage group, with a crossover rate of 7.4 × 10⁻⁷
  per bp within chromosomes (13.5 kb/cM, the euchromatic core rate of
  Jiang et al. 2011) and independent assortment between them ([section
  6.3](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_63-recombination)).
- `GENOME_MODE` changes only the coordinates: `"full"` (24.2 Mb, the
  default) or `"core"` (subtelomeres masked, about 21.8 Mb). Both use
  the same recombination rate. Future work will include exact
  coordinates for the ‘core’ genome, for now this is simplified as a
  smaller subset than the full genome.
- **No mutation.** The genome is a neutral scaffold, and all genetics
  come from the recorded genealogy. At every position each genome
  descends from exactly one root genome, a founder template or an
  import, and
  [`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md)
  paints alleles on the root genomes from a panel’s population-level
  allele frequencies (PLAF), so each genome carries its root genome’s
  allele ([section
  14.4](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_144-genotype-data)).
  This makes IBD exact, with no ascertainment, but rules out anything
  that needs sequence divergence or selection. Overlaying mutations with
  msprime, to generate realistic sequence data, is planned (see the
  [roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html)).

The recorded genealogy is a forest, i.e. each founder lineage and each
import is an independent root, and about most pairs never coalesce.
tskit’s branch-mode `diversity()` and `divergence()` are therefore not
relatedness measures here; use
[`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
or
[`arg_tmrca()`](https://shaziaruybal.github.io/malariafwd/reference/arg_tmrca.md).
Future work to integrate `msprime` `sim_mutations()` and `recapitate()`.

If you read the tree sequence with tskit yourself, there are two
considerations. Because `tskit` assumes diploid individuals, the tree
sequence represents a diploid genome and `ts.samples()` are SLiM’s
vacant placeholder nodes, which must be filtered out. The rows of
tskit’s
[`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md)
are pieces of paths through the trees, which must be merged by ancestor
and cut at the chromosome junctions ([section
6.3](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_63-recombination)).
The package’s IBD and ARG functions do both, and
[`?trees_path`](https://shaziaruybal.github.io/malariafwd/reference/trees_path.md)
gives the details.

------------------------------------------------------------------------

## 8. Importation

Imports arrive in three ways, which add together:

| parameter | behaviour | modifiers |
|----|----|----|
| `IMPORT_RATE_PER_TICK` | a Poisson rate of arrivals per day, between `IMPORT_START` and `IMPORT_END` | the seasonal factor of biting ([section 4](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_4-mosquitoes)), floored at 0, and `IMPORT_RATE_BOOST` from `RESURGENCE_TRIGGER_TICK` |
| `N_IMPORTS_PER_TICK` | a fixed number a day, between `IMPORT_START` and `IMPORT_END` | none |
| `IMPORT_TICK` / `N_IMPORTS` | a single pulse | none |

The rate follows the season because travel, or transmission where the
travellers were infected, can follow the same season. Local vector
control (`INTERVENTION_*`) does not scale imports, which are infections
acquired elsewhere; a border measure is `IMPORT_RATE_BOOST` or the
import window itself (D37). The fixed count and the pulse are values the
user sets directly, so nothing scales them.

Imports have the same outcomes as a bite (a primary, a batch, or both)
and are flagged `is_imported`. Their relapses inherit the flag, so an
imported relapse is its own category. Imports go to hosts chosen
uniformly at random, so an import can land in a host that already
carries a clone (D40). A host already carrying `MAX_MOI` blood-stage
lineages takes none, which is logged as `vh_inoculation_import_no_take`.
Each host takes at most one import a day, so a day’s imports beyond
`N_HOSTS` are dropped, and
[`vivax_params()`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md)
warns when the settings make that likely. A pulse or an import window
set outside the run brings nothing (see
[`?vivax_params`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md)).
A population seeded only by imports is `N_FOUNDER_HOSTS = 0` with an
import on a day of the run.

Imported genotypes are unrelated to each other and to local parasites,
because there is no structured source population. Imports are therefore
as easy to tell apart from local parasites as they can be, so any result
on detecting imports is an upper bound (assumption 9, [section
11](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_11-assumptions-and-simplifications)).
A structured source population is planned, since this too can be
genetically explicit (see the
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html)).

------------------------------------------------------------------------

## 9. Interventions and the observation layer

These features are included in the current model, but ongiong work will
extend them (see the
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html)).

All interventions are off by default.

### Vector control and seasonality

Seasonality and vector control scale the biting rate. Seasonality is
described in [section
4](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_4-mosquitoes).
Vector control (`INTERVENTION_*`) scales biting only, not imports
([section
8](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_8-importation),
D37), and does not affect treatment (D30).

### Case management

Case management has its own window, `TREATMENT_START` to
`TREATMENT_END`, by default the whole run. The window gates the decision
to treat, not the delivery, so a case detected on the programme’s last
day still gets its course.

Blood-stage treatment (`BLOODCURE_COVERAGE`) is decided when a case
arises and given to the host later. Each day after the case, the course
arrives with probability 1/`TREATMENT_DELAY`, so the delay is at least
one day, with a mean of `TREATMENT_DELAY` (7 by default; D32). A course
clears every patent blood-stage clone the host carries, not only the
clone that caused the case (D31). A host has one course at a time, and a
treated case stays infectious until the course arrives.

### Radical cure

Radical cure is given only with a blood-stage course. `RADCURE_COVERAGE`
is the probability of radical cure given treatment, so it has no effect
unless `BLOODCURE_COVERAGE > 0`, because primaquine is never given
without a schizonticide (D31). It acts on the liver stage only and does
not clear the current blood-stage infection. By default it succeeds or
fails for the whole person (`RADCURE_MODE = "person"`): with
`P_RAD_SURVIVAL = 0.29` it cures about 71% of people, close to the 70%
effectiveness that White et al. (2018) assume for a 14-day primaquine
course with poor adherence. `RADCURE_MODE = "hypnozoite"` gives each
hypnozoite its own draw. It is the only mode that can clear part of a
reservoir, and so the only one that changes the diversity of the
relapses after treatment.

### Treatment failure

A clone that survives a course either persists at full density
(`bloodcure_persist`) or, with probability `P_RECRUD_GIVEN_FAIL`, is
suppressed below patency (`bloodcure_subpatent`). A suppressed clone
re-expands later as a recrudescence, unless an MDA round clears it first
([section
9a](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_9a-recurrence-and-persistence-relapse-reinfection-recrudescence),
D33).

### No post-treatment prophylaxis

A course clears what is there and then stops. It leaves no period of
drug protection, so a treated host can be reinfected, or relapse, the
next day. Real schizonticides protect for weeks (chloroquine for about a
month), and radical cure also blocks new hypnozoite batches for a time.
Recurrence is therefore overstated wherever treatment coverage is
appreciable, and short recurrence intervals most of all (assumption 18,
[section
11](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_11-assumptions-and-simplifications)).
Post-treatment prophylaxis is planned (see the
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html)).

### Mass drug administration (MDA)

On day `MDA_TICK`, each host is covered with probability `MDA_COVERAGE`
(D35), whether or not they are infected, so the coverage is that of the
whole population. The course is the case-management course, blood-stage
drugs and radical cure, so `RADCURE_MODE` applies and a clone can be
suppressed below patency. The courses given to hosts that carry
parasites or hypnozoites are logged as `mda_bloodcure_given` and
`mda_radcure_given`.

MDA does not wait for symptoms, so it also reaches a clone that became
patent earlier that day (the day’s imports arrive after the round,
[section
2.1](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_21-tick-pseudocode))
and subpatent clones. It clears a subpatent clone with probability 1 −
`P_BLOODCURE_SURVIVAL`, which cancels its recrudescence
(`mda_subpatent_clear`); a subpatent clone that survives keeps its
schedule. Unlike case management, MDA ignores the treatment window. When
a founder host carries a copy of another founder’s genome, the round
must be on day 2 or later (D40).

### Resurgence boosts

From `RESURGENCE_TRIGGER_TICK`, the boosts multiply biting
(`BITING_RATE_BOOST`), activation (`ALPHA_ACTIVATE_BOOST`), batch size
(`NU_HYPNOZOITE_BATCH_BOOST`) and imports (`IMPORT_RATE_BOOST`), so one
scenario can run a quiet baseline and then switch on a single mechanism.
Each multiplier is 1 by default and holds from the trigger day to the
end of the run, so a boost is a step change and not a pulse. The two
that act on the reservoir reach it differently. The activation boost
reaches every dormant hypnozoite, those left before the trigger
included, and is capped at 1 − `MU_HYPNOZOITE` a day so that the
competing-risk draws stay valid ([section
5.1](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_51-formal-specification)).
The batch-size boost applies only to the batches that later bites leave,
so a reservoir built before the trigger keeps the sizes it was given.

### Observation layer

A true case becomes a detected case, reported and genotyped, with
probability `P_DETECT_PRIMARY`, `P_DETECT_RELAPSE` or `P_DETECT_RECRUD`.
The draw is made once per bite, for all the genotypes it delivers, and
once per import, activation or recrudescence, so one bite cannot be
detected and treated for one of its genotypes but not another (D29).
Relapses are often subpatent, so a realistic setting is much lower for
them, such as 0.15. Ross et al. (2025) put the detectability of a
recurrence at 0.13 to 0.49 of that of a primary infection, so
`P_DETECT_RECRUD` should usually be well below `P_DETECT_PRIMARY`.
Detected cases form the observed line list and can trigger case-based
treatment. A bite that leaves only hypnozoites (possible when
`P_PRIMARY < 1`) has no blood stage, so it is not a case and gets no
course (D29), as for an import.

Detection depends on a case’s origin only through these three
probabilities, so active and passive surveillance cannot be told apart
(assumption 10, [section
11](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_11-assumptions-and-simplifications)).

------------------------------------------------------------------------

## 9a. Recurrence and persistence: relapse, reinfection, recrudescence

A recurrence in *P. vivax* has several possible causes, and the model
represents all of them.

| state | mechanism | genome |
|----|----|----|
| reinfection | a new mosquito bite, or an import | a new genome, unrelated or related only through the local population |
| relapse | a hypnozoite reactivates in the liver | a new genome, clonal to the inoculation that left the batch |
| recrudescence | a clone that survived a treatment course re-expands to patency | a new genome, clonal to the suppressed clone it came from |
| persistence | a clone that was never cleared: a patent clone clears only by its daily draw ([section 3](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_3-human-hosts)), and a subpatent one makes no draw at all | no new genome: the clone already in the host |

Only the first three are recurrences, and only they begin a clone, so
[`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md)
labels those three and imports; persistence has no `origin` of its own,
because nothing is acquired. It is in the table because a later blood
sample cannot tell it from a recurrence.

A relapse that starts while a patent clone of its own lineage is still
in the host is a relapse too, and the observation layer can report it,
but a real observer could not see it as a recurrence ([section
5](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_5-the-hypnozoite-reservoir)).

**How a recrudescence happens.** A blood-stage course fails on a clone
with probability `P_BLOODCURE_SURVIVAL`. That clone then either carries
on at full density or, with probability `P_RECRUD_GIVEN_FAIL`, is
suppressed below patency. A suppressed clone is still present but is not
part of an episode: it does not count toward `moi_active`, it cannot be
detected, and a later case course does not reach it, though an MDA round
does ([section
9](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_9-interventions-and-the-observation-layer)).
After a delay it re-expands, logged as `recrudescence`.

A suppressed clone does not clear naturally, so every suppressed clone
recrudesces unless an MDA round clears it first. `P_RECRUD_GIVEN_FAIL`
is P(suppressed \| the course failed), and without MDA it is exactly
P(recrudescence \| the course failed), which corresponds to the failure
rate of a WHO therapeutic efficacy study.

**The delay** is geometric with mean `MEAN_RECRUD_DELAY` = 10.5 days and
at least one day: each day after the suppression the clone re-expands
with probability 1/10.5. `RECRUD_DELAY_DIST` can also be `"poisson"` or
`"fixed"`. The geometric delay is the discrete form of the exponential
delay that Taylor et al. (2019) fit. The mean of 10.5 days is an
assumption from the literature, not an estimate from data: it is the
reciprocal of Taylor et al.’s posterior median (0.095 a day), but they
fix the rate with a strongly informative Gamma(100, 1000) prior (mean
0.1 a day) for identifiability, and the posterior barely moves from it.
Test it with a sweep (S10, [sensitivity analysis
considerations](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#sensitivity-analysis-considerations)).
At 10.5 days the median gap is 7 days, and about 94% of recrudescences
come within 28 days. See D32 and D34.

**A recrudescence creates a new genome**, a clone of the suppressed one,
which is then retired, as a relapse does. So each episode has one
`pedigree_id`, the recurrence has its own node in the ARG, dated at the
recurrence rather than at the original inoculation, and its IBD of 1 to
the earlier episode is measured between two genomes. The new genome
keeps the `lineage_id`, so the replacement leaves the host’s COI
unchanged. See D33.

**A case, but not an acquisition.** A recrudescence is a new case but
not a new acquisition, because the genotype was already in the host. So:

- [`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md)
  gives it its own `origin`, and it appears in case counts, incidence
  and host timelines.
- It is left out of the force-of-infection rates.
  [`force_of_infection()`](https://shaziaruybal.github.io/malariafwd/reference/force_of_infection.md)
  returns it as its own row with `is_acquisition = FALSE`; sum only the
  acquisition rows for FOI or molFOB.
- [`relapse_fraction()`](https://shaziaruybal.github.io/malariafwd/reference/relapse_fraction.md)
  reports two readings, both counted per clone onset:
  `relapse_frac_acquisitions`, relapses over acquisitions (the unit of
  the relapse-fraction calibration target, [section
  13](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_13-calibration-status)),
  and `relapse_frac_episodes`, relapses over every case, recrudescences
  included.
- `rc_by_origin(unit =)` can credit onward transmission to the
  recurrence (`"episode"`) or to the infection that brought the clone in
  (`"acquisition"`). Onward transmission includes the relapses that an
  infector’s bites cause in other hosts
  ([`transmission_links()`](https://shaziaruybal.github.io/malariafwd/reference/transmission_links.md)).

A molFOB measured by comparing genotypes between study visits would
often count a recrudescence, or a persisting clone, as a new clone,
because the clone was undetectable at the previous visit. The difference
between the two molFOB readings estimates that bias.

**Subpatent clones and transmission.** Patency and infectiousness are
separate properties. A suppressed clone is undetectable but still
transmissible at `SUBPATENT_INFECTIVITY` (0.15 by default; 0.035–0.10 in
the individual-based model of White et al. 2018; 0.10–0.20 from the
mosquito-feeding studies compiled by Koepfli et al. 2021, their Fig 5,
in which microscopy-positive carriers are 5–10× more infective than
submicroscopic ones, a *P. vivax* study in Brazil the exception). The
model therefore keeps three lineage counts: patent (`moi_active`,
episodes), transmissible (the host’s infectious state and the bite loop)
and present at all (the `MAX_MOI` capacity check); see D11.

**Off by default.** `P_RECRUD_GIVEN_FAIL = 0`, and there is no treatment
(`BLOODCURE_COVERAGE = 0`), so a default run has no recrudescence. This
matches the evidence: Taylor et al. (2019, 1,441 recurrences) put
recrudescence at 0.2–0.3% of recurrences after chloroquine or
artesunate. Recrudescence matters mainly in a chloroquine-resistant
setting.

------------------------------------------------------------------------

## 10. Parameters

Every parameter, by group, with its default, unit, the values it may
take and what it means. The tables are generated from the package’s
parameter dictionary. In R,
[`param_info()`](https://shaziaruybal.github.io/malariafwd/reference/param_info.md)
gives the same table, and
[`?vivax_params`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md)
explains the conventions: time is in days, a duration is the mean of a
geometric duration, the λ values are rates before zero-truncation
([section
6.1](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_61-the-zero-truncated-count-distributions)),
and the `allowed` column is what
[`vivax_params()`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md)
accepts (D42; D43 for runs started with `slim -d`). Day 99999 is what
the defaults use for “never”. `GENOME_LENGTH`, `N_CHROMOSOMES` and
`RECOMB_WITHIN` are computed rather than set, and written to
`params.tsv`.

### Run

Length, label and what is recorded.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `SIM_DAYS` | 365 | days | whole number in \[2, 1e9\]; a run that reaches day 99999 must move the days that default to 99999 past its end | Length of the run; one tick is one day. A run that goes extinct, or never starts, ends sooner. |
| `SIM_ID` | “default” | \- | text; UTF-8, without control characters | A label for the run, written into params.tsv. Keep it to ASCII on Windows: a non-ASCII label does not survive the way the run’s arguments reach SLiM there, and the run fails. |
| `VERBOSE` | FALSE | \- | TRUE or FALSE | Narrate every event in run.log. The outputs are the same either way. |
| `RETAIN_FULL_HISTORY` | TRUE | \- | TRUE or FALSE | Keep every genome in the tree sequence, which IBD to infections that have already cleared needs. With FALSE most earlier genomes leave the tree, and ibd_pairs() warns that the ids it was asked about are absent; they look up as NA. |

### Population

Hosts, mosquitoes and the founding infections.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `N_HOSTS` | 40 | hosts | whole number \>= 1 | Humans; the number is constant. |
| `N_MOSQ` | 100 | mosquitoes | whole number \>= 1 | Mosquitoes; the number is constant, and every one starts uninfected. |
| `N_FOUNDER_HOSTS` | 12 | hosts | whole number \>= 0; at most N_HOSTS; 0 needs an import path inside the run | Hosts infected at the start: establishment, whether the epidemic sustains itself. |
| `N_FOUNDER_LINEAGES` | N_FOUNDER_HOSTS | genomes | whole number \>= 0; at most N_FOUNDER_HOSTS, and at least 1 when there are founder hosts | Distinct founding genomes among the founder hosts; the others carry clonal copies, seeded on day 2. The genealogical diversity knob: fewer lineages give higher background relatedness at the same establishment. |

### Transmission

Bites, infection and the mosquito’s incubation.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `BITING_RATE` | 0.1 | per mosquito per day | number \> 0; a mosquito bites at most once a day, so it warns when the peak over the run, with its seasonal, intervention and resurgence multipliers, passes 1 | Daily probability that a mosquito bites. Bites per human per day are BITING_RATE x N_MOSQ / N_HOSTS, not this value. |
| `P_TRANS_VH` | 0.5 | probability | number in \[0, 1\] | b: an infectious bite infects the human. |
| `P_TRANS_HV` | 0.5 | probability | number in \[0, 1\] | c: a mosquito that bites an infectious human takes up parasites. |
| `MOSQ_LIFESPAN` | 10 | days | number \>= 1 | Mean mosquito lifespan: a mosquito dies each day with probability 1/MOSQ_LIFESPAN. |
| `EIP_DAYS` | 10 | days | whole number \>= 0 | Extrinsic incubation period: days from uptake until a mosquito’s products can be transmitted (fixed). |
| `MAX_MOI` | 20 | lineages | whole number \>= 1 | A host already carrying this many blood-stage lineages, patent or subpatent, takes no new inoculation, counting the clones it gained earlier that day. Relapses bypass it, and a bite that delivers several genotypes is admitted whole. 1 means no superinfection; at 20 it is a guard that seldom binds. |
| `MAX_LINEAGES_PER_MOSQ` | 20 | lineages | whole number \>= 0 | A mosquito carrying this many lineages takes up no more. One uptake can add up to four per oocyst, so the count can pass it. |

### Blood stage

A clone’s duration and its infectiousness to mosquitoes.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `MEAN_BLOOD_STAGE_DURATION` | 60 | days | number \>= 1 | Mean duration of a blood-stage clone: it clears each day with probability 1/MEAN_BLOOD_STAGE_DURATION. Source: White et al. (2014). |
| `P_PRIMARY` | 1 | probability | number in \[0, 1\] | A transmitted genotype causes a blood-stage primary; its hypnozoite batch is drawn either way. Source: White et al. (2014), base model. |
| `P_GAMETOCYTE` | 1 | probability | number in \[0, 1\] | An infection carries gametocytes, drawn once per infection. Vivax: about 0.9. |
| `GAMETOCYTE_DELAY` | 0 | days | whole number \>= 0 | Days from blood-stage onset until a clone can infect mosquitoes (fixed). 0 acts as 1: a clone is first taken up the day after it appears. Vivax: about 2 to 3 days. |

### Mosquito uptake and co-transmission

How many oocysts an uptake forms, and how many genotypes a bite
delivers. Both lambdas are pre-truncation rates; 0 for both gives one
oocyst per uptake and one genotype per bite, and the defaults let a bite
co-transmit several.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `LAMBDA_OOCYSTS` | 2 | oocysts | number in \[0, 1000\]; with K_OOCYSTS, the mean count per uptake is at most 1000 | Pre-truncation rate of the zero-truncated number of oocysts per successful uptake, each its own meiosis; 0 gives exactly one, and the default a mean of 2.31. See uptake_moments() and uptake_calibrate(). Source: membrane feeds of wild An. arabiensis in Ethiopia give a median of 7.2 oocysts per midgut (Ayele et al. 2023). |
| `K_OOCYSTS` | 0 | \- | number \>= 0; 0, or at least 0.001 | Negative-binomial dispersion of the oocyst count (variance lambda + lambda^2 / K); 0 is Poisson. It applies to oocysts only. Vivax oocyst counts are overdispersed. |
| `LAMBDA_SPOROZOITES` | 2 | products per bite | number in \[0, 1000\] | Pre-truncation rate of the zero-truncated number of a mosquito’s products an infectious bite samples, repeats of a lineage counted once, so a bite can deliver several genotypes; 0 gives one genotype per bite. No study has measured the genotypes a natural bite delivers, so the default is an assumption to sweep. |

### Hypnozoite reservoir

The liver-stage batches a bite seeds, and their activation and death.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `NU_HYPNOZOITE_BATCH` | 3 | hypnozoites per bite | number in \[0, 1e6\]; times its boost, at most 1e6 once the trigger falls inside the run | Mean of the geometric hypnozoite batch an infectious bite seeds, split over the genotypes it delivers. Inside all four calibration targets at moderate transmission when every relapse is counted (section 13 of the model description); re-fit it per setting. Source: White et al. (2014), section 2. |
| `ALPHA_ACTIVATE` | 1/170 | per hypnozoite per day | number in \[0, 1\] | Daily probability that a hypnozoite activates: a relapse. Source: an average carriage of about 170 days (Mehra et al. 2024b); White et al. (2014) estimate 1/332. |
| `MU_HYPNOZOITE` | 1/442 | per hypnozoite per day | number in (0, 1\] | Daily probability that a hypnozoite dies, also while latent. Source: as in Mehra et al. (2024a), who credit White et al. (2014), whose table gives 1/425. |
| `K_LATENCY` | 0 | stages | whole number \>= 0 | Latency stages a batch passes before it can activate: 0 is tropical, 2 temperate. Source: White et al. (2014). |
| `DELTA_LATENCY` | 1/100 | per day | number in (0, 1\]; checked only when K_LATENCY \> 0 | Daily probability that a latent batch moves on one stage. |

### Genome

The neutral PvP01 genome the model simulates; the mutation rate is 0.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `GENOME_MODE` | “full” | \- | “full” or “core” | “full”: the 14 PvP01 chromosomes at full length (24.2 Mb); “core”: each at 90% of its length, a placeholder for the core genome. |
| `CHROMOSOMES` | “1-14” | \- | text; chromosome numbers 1 to 14, each once, separated by commas, with low-high ranges | Which PvP01 chromosomes to simulate, such as “1-14” or “1-3,5”. |
| `RECOMB_RATE` | -1 | per bp | number \<= 0.5; 0 or below means the default map rate, 7.4e-7 | Crossover rate within a chromosome; chromosomes assort independently. Run time grows steeply with it. Source: Jiang et al. (2011). |

### Seasonality and vector control

Factors on the biting rate; seasonality also acts on the Poisson import
rate.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `SEASONAL_AMP` | 0 | \- | number \>= 0 | Amplitude A of the seasonal factor 1 + A cos(2 pi (t - SEASONAL_PHASE) / 365), floored at 0, on biting and on the Poisson import rate; 0 means no seasonality. |
| `SEASONAL_PHASE` | 0 | day of the year | number | Day of the year of the seasonal peak. |
| `INTERVENTION_START` | 99999 (never) | day | whole number | First day of vector control. |
| `INTERVENTION_END` | 99999 (never) | day | whole number | Vector control acts on days INTERVENTION_START to INTERVENTION_END - 1. |
| `INTERVENTION_EFFICACY` | 0 | fraction | number in \[0, 1\] | Biting is multiplied by 1 - INTERVENTION_EFFICACY inside the window; importation and treatment are not affected. |

### Detection and case management

A case is detected, decided where it arises and treated later, on the
host; radical cure is nested in a blood-stage course. Off by default.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `P_DETECT_PRIMARY` | 1 | probability | number in \[0, 1\] | A primary infection or an import is detected, drawn once per bite (for all the genotypes it delivers) or per import. |
| `P_DETECT_RELAPSE` | 1 | probability | number in \[0, 1\] | A relapse is detected, drawn once per activation. Relapses are often subpatent, so a realistic value is lower. |
| `BLOODCURE_COVERAGE` | 0 | probability | number in \[0, 1\] | A detected case is treated: a course clears each patent clone the host carries, unless the clone survives. 0 turns the whole treatment path off. |
| `P_BLOODCURE_SURVIVAL` | 0 | probability | number in \[0, 1\] | A clone survives a course: a patent one, or under MDA a subpatent one too. Source: about 0.10 in the literature. |
| `RADCURE_COVERAGE` | 0 | probability | number in \[0, 1\] | A treated case also gets radical cure: a probability given treatment, not a coverage of its own, so it does nothing unless BLOODCURE_COVERAGE \> 0. |
| `P_RAD_SURVIVAL` | 0.29 | probability | number in \[0, 1\] | Radical cure fails: the patient’s whole reservoir survives (RADCURE_MODE “person”), about 71% cure; or each hypnozoite survives (“hypnozoite”), where the same number would mean 95% efficacy. Source: near the 70% effectiveness White et al. (2018) assume for a 14-day primaquine course, given poor adherence. |
| `RADCURE_MODE` | “person” | \- | “person” or “hypnozoite” | The unit of radical-cure failure: “person”, or “hypnozoite”, which thins the reservoir hypnozoite by hypnozoite and is the only mode that can clear part of it. |
| `TREATMENT_DELAY` | 7 | days | number in \[1, 1e6\] | Mean days from a case to its course: geometric, at least one day, so a course never lands on the day the case arises. Source: White et al. (2014) use 7 days. |
| `TREATMENT_START` | 0 | day | whole number | First day on which a detected case can be prescribed a course; case management has its own window, separate from vector control. |
| `TREATMENT_END` | 99999 (never) | day | whole number | Cases detected on days TREATMENT_START to TREATMENT_END - 1 are treated. The window gates the decision, not the delivery: a course prescribed before the end still arrives. |

### Mass drug administration

One round, through the same course as case management.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `MDA_TICK` | 99999 (never) | day | whole number; not 1 when a founder host carries a copy of another founder’s genome | Day of one MDA round, through the same course as case management: blood-stage drugs and radical cure, whatever RADCURE_COVERAGE is, for each host it reaches. It also reaches subpatent clones and clones that became patent that day, and it is not gated by the treatment window. |
| `MDA_COVERAGE` | 1 | probability | number in \[0, 1\] | The round reaches a host, drawn for each host. |

### Recrudescence

A clone that survives a course can be suppressed below patency and
return. Off by default.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `P_RECRUD_GIVEN_FAIL` | 0 | probability | number in \[0, 1\] | A clone that survives a course is suppressed below patency, to recrudesce later, rather than persisting. At 0 the third recurrence state is inert, which matches recrudescence being 0.2 to 0.3% of recurrences after chloroquine or artesunate. Source: Taylor et al. (2019). |
| `MEAN_RECRUD_DELAY` | 10.5 | days | number in \[1, 1e6\] | Mean days from suppression to recrudescence, at least one; a literature assumption pending parameterisation. Geometric at the default: a median of 7 days, about 94% within 28 days. Source: close to the prior of Taylor et al. (2019). |
| `RECRUD_DELAY_DIST` | “geometric” | \- | “geometric” or “poisson” or “fixed” | Shape of that delay: “geometric”, the discrete form of an exponential delay; “poisson”, 1 + Poisson(D - 1) with mean D, a tight-window sensitivity arm; or “fixed”, round(D) days with halves rounded up (11 days at 10.5). Every shape is at least one day. |
| `P_DETECT_RECRUD` | 0.5 | probability | number in \[0, 1\] | A recrudescence is detected; it should usually sit well below P_DETECT_PRIMARY. Source: Ross et al. (2025) put recurrence detectability at 0.13 to 0.49 of a primary’s. |
| `SUBPATENT_INFECTIVITY` | 0.15 | relative | number in \[0, 1\] | Infectiousness of a suppressed clone relative to a patent one. Neither 0 nor 1 is defensible. Source: 0.035 to 0.10 in the model of White et al. (2018); 0.10 to 0.20 from the feeding studies compiled by Koepfli et al. (2021, Fig 5). |

### Resurgence

Multipliers that switch on from one day, to start a resurgence.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `RESURGENCE_TRIGGER_TICK` | 99999 (never) | day | whole number | Day from which the four boosts apply. |
| `BITING_RATE_BOOST` | 1 | multiplier | number \>= 0 | Multiplies BITING_RATE from the trigger. |
| `ALPHA_ACTIVATE_BOOST` | 1 | multiplier | number \>= 0 | Multiplies ALPHA_ACTIVATE from the trigger, capped so that activation and death stay within one day’s probability. |
| `NU_HYPNOZOITE_BATCH_BOOST` | 1 | multiplier | number \>= 0 | Multiplies NU_HYPNOZOITE_BATCH from the trigger. |

### Importation

Three routes, which add up: a pulse, and a fixed daily count and a
Poisson rate in a window. Each host takes at most one import a day, and
a host at MAX_MOI takes none.

| parameter | default | unit | allowed | meaning |
|----|----|----|----|----|
| `IMPORT_TICK` | 99999 (never) | day | whole number | Day of one pulse of N_IMPORTS imports. |
| `N_IMPORTS` | 0 | imports | whole number \>= 0; warns above N_HOSTS | Size of the pulse. |
| `IMPORT_START` | 99999 (never) | day | whole number | First day of the import window. |
| `IMPORT_END` | 99999 (never) | day | whole number | Imports in the window arrive on days max(1, IMPORT_START) to min(IMPORT_END - 1, SIM_DAYS). |
| `N_IMPORTS_PER_TICK` | 0 | imports a day | whole number \>= 0; warns when a day’s fixed imports exceed N_HOSTS | A fixed number of imports on each day of the window. |
| `IMPORT_RATE_PER_TICK` | 0 | imports a day | number in \[0, 1e6\]; at its seasonal and boosted peak, at most 1e6 a day | Mean of a Poisson number of imports on each day of the window; it follows the season. |
| `IMPORT_RATE_BOOST` | 1 | multiplier | number \>= 0 | Multiplies IMPORT_RATE_PER_TICK from RESURGENCE_TRIGGER_TICK. |

------------------------------------------------------------------------

## 11. Assumptions and simplifications

Each assumption, and what it means for your results. The
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html) says
which of them are planned to change.

| \# | assumption | consequence |
|----|----|----|
| 1 | **No immunity of any kind** | no age-prevalence gradient, no decline in density or detectability with exposure, no transmission-blocking immunity. Immunity would confound the genetic signal. |
| 2 | **No liver-stage delay** | the blood stage starts at inoculation, so the intervals between recurrences are about 9 days too short |
| 3 | **Neutral genome, zero mutation** | no selection, no drug resistance, no sequence divergence; IBD is exact |
| 4 | **Fixed vector population, fixed EIP** | no larval ecology, no temperature dependence, no vector fitness cost of burden |
| 5 | **A bite’s hypnozoites are clones of the genotypes it brings to the blood** | reservoir ⊆ blood-stage genotypes, so no relapse raises a genotype the host’s blood never carried; with co-transmission one bite can still seed several of them |
| 6 | **Equal oocyst productivity** | every oocyst contributes weight 4; real oocysts vary (~1,500–5,000 sporozoites) |
| 7 | **Gametocyte pool = infection counts** | outcrossing draws uniformly over *Individuals*; real outcrossing depends on each clone’s gametocyte **density**, governed by replication and immunity |
| 8 | **Within-host densities not modelled** | no competition between clones, no density-dependent detectability |
| 9 | **Imports unrelated to local parasites** | imports maximally distinguishable; an upper bound on import-detection performance |
| 10 | **Detection not origin-dependent** | active vs passive surveillance indistinguishable |
| 11 | **Homogeneous mixing** | no spatial structure, no household clustering, no heterogeneous biting |
| 12 | **`NU_HYPNOZOITE_BATCH` is fitted to one setting** | shipped at 3, the middle of ν = 2.5 to 3.5, the values inside all four calibration targets on every seed at moderate transmission ([section 13](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_13-calibration-status)); re-fit it per setting against relapse rate / fraction |
| 13 | **Recrudescence is off by default** | `P_RECRUD_GIVEN_FAIL = 0` and `BLOODCURE_COVERAGE = 0`, so a default run has no recrudescence. That matches the evidence (0.2–0.3% of recurrences after chloroquine or artesunate, Taylor et al. 2019), but it means recrudescence matters only in a chloroquine-resistant setting, which is not calibrated |
| 14 | **No natural clearance while subpatent** | every suppressed clone eventually recrudesces unless an MDA round clears it, which is what makes `P_RECRUD_GIVEN_FAIL`, without MDA, exactly P(recrudescence \| failure) and comparable to the failure rate of a WHO therapeutic efficacy study. Immune clearance of a suppressed infection is not represented |
| 15 | **Clearance does not depend on how long a clone has been in the blood** | every patent clone clears with the same daily probability, 1/`MEAN_BLOOD_STAGE_DURATION`, so a recrudescent episode is as likely to clear as a new infection, and a clone cycling through repeated suppression has no ceiling on its total persistence |
| 16 | **Subpatent infectivity is a single constant** | `SUBPATENT_INFECTIVITY` applies one relative weight to every suppressed clone; real infectivity is a continuous function of gametocyte density |
| 17 | **One course at a time per host** | a second case arising while a course is pending does not schedule another; `tx_pending` gates it |
| 18 | **No post-treatment prophylaxis** | a course leaves no period of drug protection, so a treated host can be reinfected or relapse the next day. Recurrence is therefore overstated wherever treatment coverage is appreciable, short intervals most of all. For the same reason, the recrudescence delay should be calibrated only once prophylaxis is in the model. Planned: protection that wanes after each course |

------------------------------------------------------------------------

## 12. Relationship to existing models

Below we describe existing *P. vivax* epidemiological/transmission
models and *Plasmodium* genetic/recombination models. \### Vivax models
with hypnozoites, without genotypes

| model | inoculation step | genotypes |
|----|----|----|
| White et al. 2014 | primary **+** Geom(ν) batch per bite | no |
| White et al. 2016, 2018 | same, + exposure heterogeneity | no |
| Mehra et al. 2024c (superinfection), 2024a (hybrid); Mehra & Taylor 2026 | same, + multiplicity of broods (the blood-stage broods a host carries at once) / immunity / branching process | no |
| Anwar et al. 2022 (multiscale) | White-derived | no |
| Champagne et al. 2022 (Swiss TPH, `VivaxModelR`) | extends White et al. 2016; case management + importation; **inverts an endemic steady state** to get λ and Rc from routine incidence | no |

The scoping review of Anwar et al. (2024) covers 48 vivax transmission
models (38 compartmental, 9 agent-based): none represent genotypes, and
White et al. (2018) and the models derived from it “do not account for
the variability in hypnozoites across mosquito bites” — which our
per-bite geometric draw does.

Notably, Mehra et al. (2024c) state the biology we do not model — “a *P.
vivax* parasite (sporozoite) injected into a human host has two possible
fates: it either gives rise to a primary (blood-stage) infection … or
develops into a hypnozoite” — but implements primary and batch in
parallel, as we do. Without genotypes the two are observationally
identical, so there was nothing to gain.

### Genotype-resolved models, without hypnozoites

| model | inoculation step | hypnozoites |
|----|----|----|
| Wong et al. 2018 | oocyst count **and infected hepatocyte count** drawn; sporozoites sampled abundance-weighted into hepatocytes; hepatocyte count = 1 excluded as degenerate | no (Pf) |
| Childs & Prosper 2017 (within-vector) | ~3,000 spz/oocyst (Poisson), 20% reach glands, **10 sporozoites per bite drawn from the pool, duplicates retained** | no (Pf) |
| EMOD genetics module | genotype-resolved Pf: chromosome structure, 25 loci, trackable recombination | vivax module unverified |
| `magenta` (Watson et al. 2021) | genotype-resolved Pf, a 24-SNP barcode: oocysts explicit (zero-truncated negative binomial, mean 2.5), each holding a parental barcode pair and four sporozoite slots; **sporozoites per bite zero-truncated geometric (mean 10), of which a fitted 20% found a blood-stage strain, duplicates retained**; recombinants made as sporozoites are drawn, two per oocyst from independent per-locus masks, so not a tetrad | no (Pf) |
| `forward-dream` (Hendry et al. 2021) | genotype-resolved Pf, an 8,000-SNP binary genome: no oocyst or sporozoite count at the human step. A vector holds n_v genome slots; a bite transmits max(1, Bin(n_v, p_v)) of them without replacement, and the host’s n_h slots are refilled from those **with replacement, duplicates kept**, so the genotypes a bite delivers are whatever the drawn slots hold. Meiosis sits on the human → vector side, all four products of each oocyst kept † | no (Pf) |
| PlasmoEpiGen (Suarez-Salazar et al. 2026) | genotype-resolved Pf, a 75-position haplotype: per bite k ~ Uniform{1..n} draws with replacement, abundance-weighted, n being the donor mosquito’s distinct mature haplotypes, **then duplicates collapsed**, so each distinct haplotype arrives once and matures after 11 d. Poisson(2) oocysts on the human → vector side, one child per heterologous pair rather than a tetrad † | no (Pf) |
| `SIMPLEGEN` / PlasmoSim | genetic-epidemiological forward simulator, in development | no |
| `krsim` | whole genome simulation in *P. falciparum*, in development | no |
| `recombuddy` | no mosquito stage; block-mosaic painting of genotypes, which [`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md) does on the recorded genealogy instead (its PLAF is the REF frequency: pass `1 - PLAF`) | — |

† the inoculation step is read from the released code, which neither
paper states.

To our best knowledge (literature and software search as of November
2026), *malariafwd* is the only model with **both** genotype resolution
and a hypnozoite reservoir. This is the key gap filled by *malariafwd*,
and it also means several inoculation-step decisions have no precedent
to defer to.

### Conventions we follow

Per-bite (not per-genotype) hypnozoite batches: White et al. 2014, Mehra
et al. 2024c and Anwar et al. 2022 (i.i.d. batches across bites).
Independent, uniform gamete draws giving P(i,j) ∝ pᵢpⱼ: Wong et
al. 2018.

------------------------------------------------------------------------

## 13. Calibration status

Which parameters are calibrated to data and which are not. The checks of
the model, with what each found, are in
[validation](https://shaziaruybal.github.io/malariafwd/VALIDATION.html).

### What is calibrated and what is not

| quantity | status |
|----|----|
| `NU_HYPNOZOITE_BATCH` | shipped at 3, inside all four calibration targets at moderate transmission when every relapse is counted, and outside the relapse-fraction target with masked relapses left out (below) |
| `BITING_RATE` | not calibrated. Transmission targets are scale-dependent (prevalence and COI move with `N_MOSQ / N_HOSTS`, and with the founder and import counts and chance fade-out at small scale), so calibrate at the scale you will publish |
| hypnozoite rates | literature values (White et al. 2014; Mehra et al. 2024a, b), not fitted |
| genome, recombination | reference values, not fitted |

**The calibration targets.** The fit scores four quantities of a run, as
[`summarise_run()`](https://shaziaruybal.github.io/malariafwd/reference/summarise_run.md)
gives them, against ranges taken from published *P. vivax* studies, each
edge from a study:

| quantity | target | lower edge | upper edge |
|----|----|----|----|
| relapses per person-year at risk | 0.4–4.5 | 37.3 recurrences per 1,000 person-months without primaquine, about 0.45 a person-year, near Peshawar, Pakistan (Leslie et al. 2008) | 4.25 relapses a person-year in the year after artesunate without primaquine, on the Thailand–Myanmar border (Chu et al. 2018) |
| molFOB: new blood-stage clones per person-year, relapses included | 1–15 | 1.06 per child-year at risk in residual transmission in Solomon Islands (Quah et al. 2019) | 15.1 per child-year at risk with two markers, children aged 1–4 in highly endemic Papua New Guinea (Koepfli et al. 2013) |
| median MOI over infected host-days | 1–2 | median 1, with 35% of infections polyclonal, in southern Ethiopia (Getachew et al. 2015) | median 2 by amplicon sequencing, in south-western Ethiopia (Zhong et al. 2018) |
| relapse fraction: relapses ÷ acquisitions | 0.45–0.9 | 45.5% of episodes classed as relapses, in an Amerindian village in French Guiana (Nacher et al. 2013) | up to 90% of new blood-stage infections, by season, in Papua New Guinean children (Ross et al. 2016); 85% of recurrences after treatment, pooled over seven countries (Commons et al. 2020) |

No study measures these quantities where the fit is made, in an
untreated population of all ages with about a third of hosts patent, so
the comparison is one of order of magnitude. The relapse rates come from
patients just treated for an episode: their fresh hypnozoite batch
raises the rate against the model’s hosts ever infected, while monthly
microscopy misses relapses into an existing infection and submicroscopic
ones, which lowers it. The molFOB values are per child, and the upper
edge is the highest population mean published. MOI depends on the
genotyping: single markers and microsatellites give lower values than
amplicon sequencing, while the model counts every distinct lineage. The
relapse fraction’s upper sources are shares of recurrences after
treatment, which sit above a population-wide share, and its lower one
rests on a time rule.

**ν against the calibration targets.** `inst/validation/calibrate_nu.R`
measures these, and `dev/calibration-table.R` writes the table below
from its results. The setting is 400 hosts, 800 mosquitoes, 5 years,
`BITING_RATE` 0.08 and 20 founder hosts carrying 10 lineages, with the
first 2 years as burn-in, as means over seeds 1 to 3. Relapses are per
person-year at risk (each host from the day after its first infection,
[derived
metrics](https://shaziaruybal.github.io/malariafwd/METRICS.html));
molFOB is the new blood-stage clones, relapses included, per person-year
of all hosts; the median MOI is over infected host-days; the EIR is over
the 3 years after burn-in. A *masked* relapse is one into a patent clone
of its own lineage (`into_patent_lineage = 1`, [section
5](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_5-the-hypnozoite-reservoir)),
which an observer could not see as a recurrence.

| ν | prevalence | relapses per person-year (0.4-4.5): all / masked left out | molFOB (1-15): all / masked left out | median MOI (1-2) | relapse fraction (0.45-0.9): all / masked left out | EIR | bites with more than one genotype |
|----|----|----|----|----|----|----|----|
| 2 | 0.05 | 0.44 / 0.17 | 0.35 / 0.24 | 1.00 | 0.57 / 0.34 | 0.31 | 0.001 |
| 2.5 | 0.23 | 1.82 / 0.58 | 2.14 / 1.27 | 1.00 | 0.60 / 0.32 | 1.63 | 0.041 |
| **3** | 0.24 | 2.41 / 0.82 | 2.57 / 1.50 | 1.00 | 0.63 / 0.37 | 1.73 | 0.079 |
| 3.5 | 0.29 | 3.17 / 0.87 | 3.41 / 1.79 | 1.00 | 0.66 / 0.34 | 2.06 | 0.091 |
| 4 | 0.41 | 4.40 / 1.22 | 5.30 / 2.69 | 1.00 | 0.69 / 0.37 | 2.81 | 0.142 |
| 4.5 | 0.44 | 5.34 / 1.11 | 6.03 / 2.60 | 1.00 | 0.72 / 0.34 | 2.98 | 0.104 |
| 5 | 0.37 | 5.57 / 1.27 | 5.42 / 2.45 | 1.00 | 0.72 / 0.36 | 2.56 | 0.132 |
| 6 | 0.57 | 8.28 / 1.79 | 9.59 / 3.92 | 1.00 | 0.76 / 0.39 | 3.66 | 0.192 |
| 8 | 0.61 | 11.85 / 2.17 | 12.96 / 4.63 | 1.33 | 0.79 / 0.40 | 3.98 | 0.242 |
| 12 | 0.76 | 20.37 / 2.52 | 22.52 / 5.76 | 1.67 | 0.85 / 0.40 | 4.81 | 0.264 |

Inside all four targets, counting every relapse: ν = 2.5, 3, 3.5, 4.
With the masked relapses left out of both readings: none of the values
tried.

At ν = 2 molFOB falls below its target (0.35), and from ν = 4.5 relapses
per person-year are above theirs, as molFOB is at ν = 12. Counting every
relapse, ν = 2.5 to 4 sits inside all four targets. Of those, 2.5, 3 and
3.5 are inside on each of the three seeds, while ν = 4 is inside on
their mean (4.40 relapses per person-year against a ceiling of 4.5) but
on two seeds of the three. The shipped ν = 3 is the middle of the three
that hold on every seed.

In this setting two-thirds of the relapses at ν = 3 are masked (about
80% in a run with the defaults, [section
5](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_5-the-hypnozoite-reservoir)),
and the masked share rises with ν, from 0.60 at ν = 2 to 0.88 at ν = 12,
as larger batches give more relapses of a lineage the host already
carries. With the masked relapses left out of both, relapses per
person-year are inside their target from ν = 2.5 to ν = 12, but the
relapse fraction stays under its floor of 0.45 at every ν tried: it
moves only between 0.32 and 0.40 across a six-fold range of ν, and is
0.37 at ν = 3. Read that way, as a genotyping study sees relapses, the
model’s relapse fraction sits at or below the lowest population estimate
found (40% in the main season in Ethiopia, Golassa & White 2017), and
below the 77–80% of Papua New Guinean children (Robinson et al. 2015;
Ross et al. 2016). That it barely moves with ν is what makes it a
property of the model at this setting rather than of ν: at ν = 8 and ν =
12 the other three readings are inside their targets, and the relapse
fraction alone keeps them out.

COI depends on both the biting rate and the uptake and inoculation
parameters, so fitting both to COI leaves them confounded. Set the
parasite parameters from biology, then calibrate `BITING_RATE` to
prevalence or the EIR.

### Sensitivity analysis considerations

Several defaults are assumptions rather than measurements, so a result
that turns on one of them needs a sweep rather than a point value. These
are the places where a choice most needs testing, ordered by how much
the answer is likely to move.
[`?vivax_params`](https://shaziaruybal.github.io/malariafwd/reference/vivax_params.md),
[`param_info()`](https://shaziaruybal.github.io/malariafwd/reference/param_info.md)
and the [Choosing parameters
vignette](https://shaziaruybal.github.io/malariafwd/articles/parameters.html)
cite them by number, and
[`run_grid()`](https://shaziaruybal.github.io/malariafwd/reference/run_grid.md)
runs a sweep over parameter sets and seeds in parallel.

| \# | target | why | status |
|----|----|----|----|
| S1 | **`LAMBDA_SPOROZOITES`** (genotypes per bite) | no measurement of genotypes per *natural* bite exists; *Saimiri* monkeys given 13,000 sporozoites intravenously, from the glands of 20 mosquitoes, carried 2 and 4 genotypes (Hazzard et al. 2024), a far larger inoculum than a bite’s | **priority** — sweep, don’t trust a point value |
| S2 | **`NU_HYPNOZOITE_BATCH`** | shipped at 3, which sits inside the four targets above at one setting; drives relapse rate, reservoir size and COI | sweep per setting |
| S3 | **`LAMBDA_OOCYSTS` / `K_OOCYSTS`** | vivax membrane-feeding counts are overdispersed (Miura et al. 2020), with a median of 7.2 oocysts a midgut in wild *An. arabiensis* (Ayele et al. 2023), against the default’s mean of 2.31 an uptake | sweep; NB option exists |
| S4 | **`GAMETOCYTE_DELAY` / `P_GAMETOCYTE`** | shipped at identity; vivax gametocytes appear early (Bousema & Drakeley 2011; Koepfli et al. 2021), so sweep a short delay and a high carriage (3 d and 0.9, say) | knobs exist for exactly this |
| S5 | **`P_DETECT_RELAPSE`** | relapses are often sub-patent; everything observational depends on it | sweep 0.15–1.0 |
| S6 | **`ALPHA_ACTIVATE` / `K_LATENCY`** | tropical vs temperate strongly changes relapse periodicity and identifiability | sweep; report tropical and temperate settings separately |
| S7 | **`MAX_MOI`** | a runaway guard that becomes the measured quantity if set low | confirm it never binds in published runs |
| S8 | **`MEAN_BLOOD_STAGE_DURATION`** | sets episode overlap and therefore polyclonality and outcrossing | sweep |
| S9 | **Scale (`N_HOSTS`, `N_MOSQ`)** | prevalence and COI are scale-dependent; a rate fitted on a small population does not transfer | always calibrate at publication scale |
| S10 | **`MEAN_RECRUD_DELAY`** | 10.5 d is a literature assumption: the one published fit fixes the rate with an informative prior, so no estimate from data exists; the delay sets how many recrudescences a 28-day follow-up sees | **pending parameterisation**; sweep (matters only with `P_RECRUD_GIVEN_FAIL > 0`) |

Per-oocyst sporozoite productivity is an assumption too, equal weight
for every oocyst, but there is no parameter to sweep: it would take a
change to the model, which the
[roadmap](https://shaziaruybal.github.io/malariafwd/ROADMAP.html)
covers.

------------------------------------------------------------------------

## 14. Outputs and cost

Each run writes its outputs to its own directory: `params.tsv` (every
parameter of the run, with its seed and the SLiM and package versions),
`events.tsv` (the event log), `state.tsv` (every host and mosquito on
every day), `plasmo.trees` (the tree sequence), and `model.slim`,
`cmdline.txt`, `run.log` and `DONE`. `?malariafwd-outputs` describes
each file, and [Reading the
outputs](https://shaziaruybal.github.io/malariafwd/articles/anatomy.html)
works through them on the demo run, including how to repeat a run
exactly. A grid of runs
([`run_grid()`](https://shaziaruybal.github.io/malariafwd/reference/run_grid.md))
also writes `grid.tsv`, which
[`load_grid()`](https://shaziaruybal.github.io/malariafwd/reference/load_grid.md)
reads. What each number read from these files means is in [derived
metrics](https://shaziaruybal.github.io/malariafwd/METRICS.html).

**Identifiers.** These are not interchangeable:

| id | meaning |
|----|----|
| `pedigree_id` | one genome (one SLiM individual); a lineage has many |
| `lineage_id` | a clonal group; passed on through clonal and selfed descent (and through an outcrossed product with no crossover, a whole copy of its parent), while a recombinant gets a new one. COI counts distinct `lineage_id` |
| `oocyst_id` | one meiosis / tetrad, ≤ 4 lineages |
| `brood_id` | the oocysts from one blood meal; used inside the model only, never written to an output |
| `inoculation_id` | one bite or one import |

### 14.1 `events.tsv` data dictionary

One row per event, in the order the events were logged; -1 means not
applicable and NA no lineage. In R,
[`?events.tsv`](https://shaziaruybal.github.io/malariafwd/reference/malariafwd-outputs.md)
gives this table.

| column | class | meaning |
|----|----|----|
| `tick` | integer | the simulation day |
| `event_id` | character | `"<tick>_<counter>"`, unique |
| `event_type` | character | the kind of event; [`event_types()`](https://shaziaruybal.github.io/malariafwd/reference/event_types.md) lists them |
| `inoculation_id` | integer | the bite or import that brought the parasite, on bite rows (`vh_inoculation` and its no-take form) and import rows (an import’s batch row, logged the next day, carries its primary’s id); -1 elsewhere |
| `mosq_id` | integer | the mosquito, on uptake, bite and `mosq_death` rows; -1 elsewhere |
| `human_id` | integer | the host; -1 only on `mosq_death` rows |
| `lineage_id` | integer | the parasite’s lineage, its clonal group; NA on recombinant uptakes, on course rows about the host (`bloodcure_given`, `radcure_given`, `radcure_failure` and their MDA forms) and on `vh_inoculation_import_no_take` |
| `parent1_lineage_id` | integer | on uptake rows, the lineage of the first gamete; NA elsewhere |
| `parent2_lineage_id` | integer | on recombinant uptake rows, the lineage of the second gamete; NA elsewhere |
| `is_recombinant` | integer | 1 on an outcrossed uptake (`hv_uptake_recombinant`), 0 elsewhere |
| `p_outcross` | double | on uptake rows, the Simpson diversity of the gametocyte pool the mosquito drew from, to 6 significant digits, a diagnostic; 0 elsewhere |
| `recipient` | character | `"mosquito"` on uptake and `mosq_death` rows, `"human"` on the others |
| `is_dormant` | integer | 1 on a hypnozoite batch’s rows (its establishment, deaths and drug clearance), 0 on blood-stage and host rows, -1 on no-take rows |
| `is_imported` | integer | 1 when the parasite was acquired by importation, carried within the host to its batches, relapses and recrudescences; a local infection by an import’s offspring is 0 |
| `pedigree_id` | integer | the genome, the key to the tree sequence (pedigree 0 is a real genome); -1 on uptake, course and no-take rows |
| `parent1_pedigree_id` | integer | the genome a row’s genome came from: a gamete of an uptake, the mosquito product of a bite, the batch of a relapse, the suppressed clone of a recrudescence; -1 where none |
| `parent2_pedigree_id` | integer | the second gamete of a recombinant uptake; -1 elsewhere |
| `n_hypnozoites` | integer | the hypnozoites a row stands for: a batch’s size when established, the number activating, dying or cleared, or the reservoir surviving a radical-cure failure; 1 on other rows |
| `oocyst_id` | integer | on an uptake row, the oocyst the mosquito made; on a local bite’s blood-stage and batch rows, every relapse of that batch and the drug clearances of its clones, the oocyst of the infecting product; -1 for founders, imports and their batches and relapses, recrudescences, and rows that do not record it (`human_clearance`, `hypnozoite_clearance`, `mosq_death`, course rows) |
| `detected` | integer | on the blood-stage onset rows of bites, imports, relapses and recrudescences, 1 if the observation layer reported the case and 0 if not; -1 elsewhere, founder seeding included |
| `into_patent_lineage` | integer | on `hypnozoite_activation` rows, 1 if a patent clone of the same lineage, born on an earlier day, was still in the host (one that ends that day counts), 0 if not; -1 elsewhere |

`into_patent_lineage` looks only at clones that began on earlier days:
activations, recrudescences and bites of the lineage on the same day do
not see one another, so two batches of one lineage that reactivate on
the same day, with no earlier clone of it in the host, are both 0
([section
5](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_5-the-hypnozoite-reservoir)).

**Event types.**
[`event_types()`](https://shaziaruybal.github.io/malariafwd/reference/event_types.md)
lists every event type, with its `stage`, whether it begins (`is_onset`)
or ends (`ends_episode`) an episode, and a `description`:

``` r

event_types()                                  # all of them
subset(event_types(), is_onset)$event_type     # every way an episode can BEGIN
subset(event_types(), ends_episode)$event_type # ...and every way one can END
```

| stage | event types |
|----|----|
| blood, onset | `vh_inoculation`, `vh_inoculation_import`, `vh_inoculation_seed`, `hypnozoite_activation`, `recrudescence` |
| blood, ends an episode | `human_clearance`, `case_bloodstage_clear`, `mda_bloodstage_clear`, `bloodcure_subpatent` |
| blood, other | `vh_inoculation_no_take`, `vh_inoculation_import_no_take`, `bloodcure_given`, `bloodcure_persist`, `mda_bloodcure_given`, `mda_subpatent_clear` |
| liver | `hypnozoite_clearance`, `radcure_given`, `radcure_failure`, `radcure_hypnozoite_clear`, `mda_radcure_given`, `mda_radcure_failure`, `mda_hypnozoite_clear` |
| vector | `hv_uptake_clonal`, `hv_uptake_recombinant`, `mosq_death` |

A `*_no_take` suffix is logged when an inoculation produces neither a
primary nor a batch, and when an import’s host already carries `MAX_MOI`
blood-stage lineages (`vh_inoculation_import_no_take`); a local bite
refused at `MAX_MOI` leaves no row. `mosq_death` is one row per parasite
genome an infected mosquito carried when it died; the deaths of
uninfected mosquitoes are not logged. `bloodcure_subpatent` ends a
patent episode without ending the infection: the clone is suppressed,
not cleared, and returns later as a `recrudescence` ([section
9a](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_9a-recurrence-and-persistence-relapse-reinfection-recrudescence)),
unless an MDA round clears it first (`mda_subpatent_clear`).

To select events, filter on `is_onset` and `ends_episode` from
[`event_types()`](https://shaziaruybal.github.io/malariafwd/reference/event_types.md)
rather than listing event types by hand;
[`episodes()`](https://shaziaruybal.github.io/malariafwd/reference/episodes.md)
does this to give every clone’s span.

**`lineage_id` does not identify a genome**, for two reasons:

1.  A selfed product keeps its parent’s `lineage_id`. `hv_uptake_clonal`
    gives a product of the same lineage, so no new id is created, and
    counting `hv_uptake_clonal` as an event that creates a lineage puts
    the same id in the graph twice.
2.  A recombinant uptake has no `lineage_id` in the event log. A tetrad
    yields four products with four ids, but a row holds one, so
    `hv_uptake_recombinant` writes `NA`. The row records that a meiosis
    happened and between which parent lineages, not what came out of it.

So the ancestry of recombinants cannot be reconstructed from
`events.tsv`. The four ids do exist, and they appear in `state.tsv` as
soon as the mosquito carries them, as in a brood reading
`156|157|158|159`. For an analysis, use `pedigree_id`, which is unique
to each genome and is recorded in the tree sequence, and take ancestry
from the tree sequence. Walking each sample’s local-tree root along the
genome gives its exact founder mosaic, the `roots` matrix of
[`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md)
([section
14.4](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_144-genotype-data)).
An analysis keyed on `lineage_id` leaves out every recombinant.

### 14.2 `state.tsv` data dictionary

One row per host and per mosquito per day;
[`load_state()`](https://shaziaruybal.github.io/malariafwd/reference/load_state.md)
gives the host rows, and `entity = "mosquito"` or `"all"` the
mosquitoes’ or both. In R,
[`?state.tsv`](https://shaziaruybal.github.io/malariafwd/reference/malariafwd-outputs.md)
gives this table.

| column | class | meaning |
|----|----|----|
| `tick` | integer | the simulation day |
| `entity_type` | character | `"human"` or `"mosquito"` |
| `entity_id` | integer | the host’s or the mosquito’s id |
| `tag` | integer | hosts: 1 if the host carries a patent blood-stage clone, or a subpatent one when `SUBPATENT_INFECTIVITY > 0`, whether or not it carries gametocytes; 0 otherwise, hypnozoites alone included; mosquitoes: 1 if it carries a parasite product, inside or past the EIP |
| `moi_active` | integer | hosts: the distinct patent blood-stage lineages (the COI), suppressed clones excluded; mosquitoes: the distinct lineages it carries, inside the EIP included |
| `moi_subpatent` | integer | hosts: the distinct lineages suppressed below patency, present but undetectable; 0 unless `P_RECRUD_GIVEN_FAIL > 0` |
| `moi_dormant` | integer | hosts: the distinct genotypes in the hypnozoite reservoir |
| `hyp_reservoir_size` | integer | hosts: the hypnozoites, the sum of the batches’ counts |
| `lineage_ids` | character | the lineages present, `\|`-separated and de-duplicated, even for one; NA when none |
| `n_transmissible` | integer | mosquitoes: the distinct lineages past the EIP; NA for hosts |
| `mosq_age_days` | integer | mosquitoes: the age in days; NA for hosts |
| `infectious_bites` | integer | hosts: the bites received that day from a mosquito carrying a product past the EIP, whatever the bite then did, the EIR’s numerator; NA for mosquitoes |

`moi_dormant` counts the distinct genotypes in the reservoir and
`hyp_reservoir_size` the hypnozoites, so the two are different
quantities.

**Prevalence is patent prevalence.** `moi_active > 0` is the model’s
prevalence, and it leaves out subpatent carriers, as a microscopy survey
would. Every calibration number here was scored against it. For total
carriage use `moi_active > 0 | moi_subpatent > 0`.
[`host_state_prevalence()`](https://shaziaruybal.github.io/malariafwd/reference/host_state_prevalence.md)
reports a host with subpatent clones and no patent one as `subpatent`,
with or without hypnozoites.

**`lineage_ids` lists the distinct lineages present, separated by `|`.**
So:

- Split it on `|`, not on a comma. A mosquito carrying `156|157|36|101`
  split on `,` gives one token, which parses as a single lineage of the
  wrong identity rather than four.
- The number of ids is a count of distinct lineages, not of genomes. A
  selfed oocyst’s four identical products appear as one id, as in
  `moi_active`, which is also a lineage count.

### 14.3 Computational cost

Most of the cost is in computing pairwise IBD, not in the simulation,
and loading the tree sequence comes second. Simulation itself is cheap
(a 150-host, 3-year run is tens of seconds). Budget accordingly when
scaling the number of sampled genomes, and prefer cross-matrices over n²
where possible. Segments cost more than the pair fractions: on a 50-host
run, the 23,436 pairs among 217 cases with their 190,151 segments take
about a second. For a few pairs among many genomes, list them:
`ibd_pairs(pairs =)` and
[`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md)
compute only the pairs given, about 0.2 ms each.
[`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md)
paints 2,000 genomes at 5,000 loci in about a second on a 300-host
3-year run, and its matrices take about 24 bytes a genome and locus (240
MB there); give large sets of genomes in batches with one seed.
[`write_vcf()`](https://shaziaruybal.github.io/malariafwd/reference/write_vcf.md)
writes that object in about a second.

### 14.4 Genotype data

[`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md)
turns a run’s genealogy into marker data with known truth.

| term | definition |
|----|----|
| root genome | a genome with no recorded ancestry: a day-1 founder template or an imported genome. At every position each genome descends from exactly one, and root genomes are unrelated |
| painting | each root genome draws its allele at each locus independently, ALT with probability `plaf`; each genome carries its root genome’s allele there |
| PLAF | the ALT frequency among the root genomes (recombuddy’s PLAF is the REF frequency) |
| clone sample | one genome: 0, 1 or missing |
| host sample | the genomes grouped by `sample_id`: 0 (REF only), 1 (ALT only), 0.5 (both present) or missing |
| truth | `roots`: the root genome behind each genome’s allele at each locus. Two genomes share a root genome exactly where [`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md) finds them sharing a common ancestor |

The root genomes’ alleles are drawn first, for every root genome of the
run, so with one seed a genome’s alleles do not depend on which other
genomes are asked for, their grouping, or the error and missingness laid
over them. Painting leaves out background relatedness and linkage
disequilibrium among root genomes, gives imports the local frequencies,
never changes an allele along the genealogy, and records which alleles a
host sample holds, not their proportions.
[`write_vcf()`](https://shaziaruybal.github.io/malariafwd/reference/write_vcf.md)
writes VCF 4.2 with one contig per simulated PvP01 chromosome (named
`PvP01_01_v2` …), each locus at its 1-based position within its
chromosome, the painting frequency as `PLAF` in `INFO`, clone samples
haploid and host samples unphased diploid (`0/1` for both alleles
present), and placeholder REF and ALT alleles unless the loci give them.

------------------------------------------------------------------------

## 15. Scope: what the model can and cannot answer

The questions the model is built to answer, beside those it cannot
answer.

| can | cannot |
|----|----|
| Can genetic data distinguish relapse from reinfection, and where does that fail? | Forecast case counts or fit an incidence time series |
| How much sequencing effort buys how much classification accuracy? | Cost-effectiveness of interventions |
| How do reservoir diversity and relatedness behave under decline and resurgence? | Age-prevalence patterns (no immunity, no age structure) |
| What do within-host relatedness metrics (iIBD, COI, %unique) actually measure in vivax? | Drug-resistance evolution (neutral genome, no selection) |
| How do survey design and ascertainment distort genetic inference? | Spatial targeting (homogeneous mixing) |
| What is the ground-truth IBD architecture behind an observed recurrence? | Anything requiring within-host parasite densities |

------------------------------------------------------------------------

## 16. Glossary

The terms used across the package, its help pages and this document.

| term | meaning |
|----|----|
| **run** / **vivax_run** | one simulation: the directory [`run_sim()`](https://shaziaruybal.github.io/malariafwd/reference/run_sim.md) writes (`params.tsv`, `events.tsv`, `state.tsv`, `plasmo.trees`), which [`load_run()`](https://shaziaruybal.github.io/malariafwd/reference/load_run.md) reads back as a `vivax_run`; every reader takes either |
| **tick** | one day; a run’s days are 1 to `SIM_DAYS`, and every `*_tick` column is a day |
| **genome** | one parasite genome, one individual of the simulation: a bite, an import, a relapse and a recrudescence each make a new one, and a batch is one genome standing for its count |
| **pedigree id** | `pedigree_id`, a genome’s id, unique within a run and the key of every genetic table; 0 is a genome and -1 means none |
| **founder** / **import** | a founder host is seeded at the start of a run; an import arrives in a host from outside the population. The root genomes are the founder templates, one per founder lineage, and the imports: founder hosts of one lineage carry clonal copies of its template (IBD 1) |
| **lineage** | a clonal group, `lineage_id`. It is passed on through clonal and selfed descent (and through an outcrossed product with no crossover, a whole copy of its parent), while a recombinant gets a new one. COI counts distinct lineages. In the package *lineage* always means this group; the genealogy is the tree sequence |
| **brood** | the oocysts from one blood meal (1 or more) |
| **oocyst** | one meiosis, producing a tetrad of ≤ 4 lineages |
| **tetrad** | the four products of one meiosis: for an outcrossed oocyst, four mosaics of the two parents, two carrying each parent’s allele at every locus, in two pairs of meiosis II sisters |
| **batch** | the hypnozoites deposited by one bite, stored as a single object with a count |
| **case** | a clone onset, one row of [`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md): a bite or an import that gave a blood-stage infection, a relapse or a recrudescence; founder seeding is not a case |
| **episode** | the clones that became patent in one host on one day: a primary (one per genotype a bite delivered), a relapse or a recrudescence, named by `episode_id`. A clone suppressed below patency is not part of an episode while it is suppressed. Readings named `_episodes` (`relapse_frac_episodes`) count clone onsets, each a row of [`classify_cases()`](https://shaziaruybal.github.io/malariafwd/reference/classify_cases.md) |
| **clone** | one blood-stage parasite genome in a host, from its onset (a bite, an import, founder seeding, a relapse or a recrudescence) to its end; [`episodes()`](https://shaziaruybal.github.io/malariafwd/reference/episodes.md) lists them |
| **recurrence** | any episode of a host after its first: relapse, reinfection or recrudescence, all represented ([section 9a](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_9a-recurrence-and-persistence-relapse-reinfection-recrudescence)). [`recurrences()`](https://shaziaruybal.github.io/malariafwd/reference/recurrences.md) pairs it with the earlier ones |
| **recrudescence** | re-expansion to patency of a clone that survived a treatment course. It creates a new genome, clonal to the suppressed clone it came from. A case but not an acquisition: no new parasite entered the host |
| **subpatent** | present in the blood but below the detection threshold: not counted in `moi_active`, not detectable and not reached by a case course (an MDA round reaches it), but still transmissible at `SUBPATENT_INFECTIVITY` |
| **suppressed clone** | a clone that survived a treatment course below patency. When it recrudesces it is retired and replaced by a new genome cloned from it, which leaves the host’s COI unchanged; an MDA round can clear it first (`mda_subpatent_clear`), which cancels the recrudescence |
| **acquisition** | a case that began a new blood-stage clone in its host: an import, a local reinfection or a relapse, but not a recrudescence. Force-of-infection rates count acquisitions; case counts count every case |
| **molFOB** | molecular force of blood-stage infection: every new blood-stage clone per person-year, whatever brought it — a bite, an import or a relapse — with recrudescences left out (they are not new clones), `molfob_clones_per_py`; `molfob_episodes_per_py` counts recrudescences too |
| **FOI** | force of infection: new blood-stage clones from bites and imports per person-year, relapses left out, `foi_per_py` |
| **EIR** | entomological inoculation rate: infectious bites per person-year, `eir_per_py` ([section 4.1](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_41-mapping-to-rossmacdonald-quantities)) |
| **COI** / **MOI** | one quantity here: the distinct patent blood-stage lineages in a host, `moi_active`. `MAX_MOI` gates new inoculations rather than capping COI: a host already carrying that many blood-stage lineages, patent or subpatent, takes no new bite or import, but relapses bypass it and a bite is admitted whole |
| **transmission link** | a parent genome of an oocyst and a genome the oocyst’s products infected: `direct` (a bite’s blood stage) or `liver` (a relapse of the batch a bite left); a host’s own relapses are not links |
| **Rc** | the case reproduction number: the mean number of secondary cases per case, by true origin, from [`rc_by_origin()`](https://shaziaruybal.github.io/malariafwd/reference/rc_by_origin.md) ([derived metrics](https://shaziaruybal.github.io/malariafwd/METRICS.html)) |
| **transmission chain** | a connected group of transmission links: `chain_id` and `chain_size` on [`transmission_links()`](https://shaziaruybal.github.io/malariafwd/reference/transmission_links.md) |
| **IBD** | identity by descent: two genomes share a stretch because both inherited it from one common ancestor; a pair’s IBD is the share of the genome they share this way ([section 6.2](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_62-tetrad-genetics-and-the-expected-ibd-ladder)) |
| **iIBD** | the mean IBD among the strains present together in one host |
| **ground-truth IBD** | IBD read from the recorded genealogy, as opposed to marker-inferred; every shared stretch counts, of any age and length |
| **IBD segment** | a maximal stretch over which two genomes descend from one common ancestor, cut at the chromosome junctions ([section 6.3](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_63-recombination)) |
| **ARG** | the ancestral recombination graph: the genealogy of every genome along the genome, recorded as the tree sequence `plasmo.trees` ([`arg_summary()`](https://shaziaruybal.github.io/malariafwd/reference/arg_summary.md)) |
| **TMRCA** | the time to the most recent common ancestor of two genomes ([`arg_tmrca()`](https://shaziaruybal.github.io/malariafwd/reference/arg_tmrca.md)) |
| **ν** | `NU_HYPNOZOITE_BATCH`, the mean number of hypnozoites one infectious bite leaves in the liver ([section 5](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_5-the-hypnozoite-reservoir)) |
| **root genome** | a genome with no recorded ancestry, a founder template or an import; every genome descends from exactly one at each position ([section 14.4](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html#id_144-genotype-data)) |
| **PLAF** | population-level allele frequency; in [`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md) the ALT frequency among the root genomes |

------------------------------------------------------------------------

## 17. Citation and licence

malariafwd is released under the MIT licence (`LICENSE`). To cite it,
use `citation("malariafwd")` or `CITATION.cff`. Please also cite SLiM
(Haller et al. 2025; Haller et al. 2019), which runs every simulation
and records its genealogy, and tskit (Kelleher et al. 2018), which reads
that genealogy; both files list these papers. `DECISIONS.md` gives the
reasons for the model’s choices, and `NEWS.md` what each release
contains.

------------------------------------------------------------------------

## 18. References

- Anwar MN, Hickson RI, Mehra S, McCaw JM, Flegg JA (2022). A multiscale
  mathematical model of *Plasmodium vivax* transmission. *Bulletin of
  Mathematical Biology* 84:81.
  <https://doi.org/10.1007/s11538-022-01036-0>
- Anwar MN, Smith L, Devine A, Mehra S, Walker CR, Ivory E, et
  al. (2024). Mathematical models of *Plasmodium vivax* transmission: a
  scoping review. *PLOS Computational Biology* 20(3):e1011931.
  <https://doi.org/10.1371/journal.pcbi.1011931>
- Auburn S, Böhme U, Steinbiss S, Trimarsanto H, Hostetler J, Sanders M,
  et al. (2016). A new *Plasmodium vivax* reference sequence with
  improved assembly of the subtelomeres reveals an abundance of *pir*
  genes. *Wellcome Open Research* 1:4.
  <https://doi.org/10.12688/wellcomeopenres.9876.1>
- Ayele T, Wondale B, Tamiru G, Eligo N, Lindtjørn B, Massebo F (2023).
  Infectivity of symptomatic *Plasmodium vivax* cases to different
  generations of wild-caught and laboratory-adapted *Anopheles
  arabiensis* using a membrane feeding assay, Ethiopia. *Current
  Research in Parasitology & Vector-Borne Diseases* 4:100137.
  <https://doi.org/10.1016/j.crpvbd.2023.100137>
- Bousema T, Drakeley C (2011). Epidemiology and infectivity of
  *Plasmodium falciparum* and *Plasmodium vivax* gametocytes in relation
  to malaria control and elimination. *Clinical Microbiology Reviews*
  24(2):377–410. <https://doi.org/10.1128/CMR.00051-10>
- Champagne C, Gerhards M, Lana J, García Espinosa B, Bradley C,
  González O, et al. (2022). Using observed incidence to calibrate the
  transmission level of a mathematical model for *Plasmodium vivax*
  dynamics including case management and importation. *Mathematical
  Biosciences* 343:108750. <https://doi.org/10.1016/j.mbs.2021.108750>
- Childs LM, Prosper OF (2017). Simulating within-vector generation of
  the malaria parasite diversity. *PLOS ONE* 12(5):e0177941.
  <https://doi.org/10.1371/journal.pone.0177941>
- Chu CS, Phyo AP, Lwin KM, Win HH, San T, Aung AA, et al. (2018).
  Comparison of the cumulative efficacy and safety of chloroquine,
  artesunate, and chloroquine-primaquine in *Plasmodium vivax* malaria.
  *Clinical Infectious Diseases* 67(10):1543–1549.
  <https://doi.org/10.1093/cid/ciy319>
- Commons RJ, Simpson JA, Watson J, White NJ, Price RN (2020).
  Estimating the proportion of *Plasmodium vivax* recurrences caused by
  relapse: a systematic review and meta-analysis. *The American Journal
  of Tropical Medicine and Hygiene* 103(3):1094–1099.
  <https://doi.org/10.4269/ajtmh.20-0186>
- Fraser C (2007). Estimating individual and household reproduction
  numbers in an emerging epidemic. *PLoS ONE* 2(8):e758.
  <https://doi.org/10.1371/journal.pone.0000758>
- Getachew S, To S, Trimarsanto H, Thriemer K, Clark TG, Petros B, et
  al. (2015). Variation in complexity of infection and transmission
  stability between neighbouring populations of *Plasmodium vivax* in
  southern Ethiopia. *PLOS ONE* 10(10):e0140780.
  <https://doi.org/10.1371/journal.pone.0140780>
- Golassa L, White MT (2017). Population-level estimates of the
  proportion of *Plasmodium vivax* blood-stage infections attributable
  to relapses among febrile patients attending Adama Malaria Diagnostic
  Centre, East Shoa Zone, Oromia, Ethiopia. *Malaria Journal* 16:301.
  <https://doi.org/10.1186/s12936-017-1944-3>
- Haller BC, Galloway J, Kelleher J, Messer PW, Ralph PL (2019).
  Tree-sequence recording in SLiM opens new horizons for forward-time
  simulation of whole genomes. *Molecular Ecology Resources*
  19(2):552–566. <https://doi.org/10.1111/1755-0998.12968>
- Haller BC, Ralph PL, Messer PW (2025). SLiM 5: eco-evolutionary
  simulations across multiple chromosomes and full genomes. *Molecular
  Biology and Evolution* 43(1):msaf313.
  <https://doi.org/10.1093/molbev/msaf313>
- Hazzard B, Sá JM, Bogale HN, Pascini TV, Ellis AC, Amin S, et
  al. (2024). Single-cell analyses of polyclonal *Plasmodium vivax*
  infections and their consequences on parasite transmission. *Nature
  Communications* 15:7625. <https://doi.org/10.1038/s41467-024-51949-8>
- Hendry JA, Kwiatkowski D, McVean G (2021). Elucidating relationships
  between *P. falciparum* prevalence and measures of genetic diversity
  with a combined genetic-epidemiological model of malaria. *PLOS
  Computational Biology* 17(8):e1009287.
  <https://doi.org/10.1371/journal.pcbi.1009287>. Code:
  <https://github.com/JasonAHendry/fwd-dream>
- Jiang H, Li N, Gopalan V, Zilversmit MM, Varma S, Nagarajan V, et
  al. (2011). High recombination rates and hotspots in a *Plasmodium
  falciparum* genetic cross. *Genome Biology* 12(4):R33.
  <https://doi.org/10.1186/gb-2011-12-4-r33>
- Kanatani S, Stiffler D, Bousema T, Yenokyan G, Sinnis P (2024).
  Revisiting the *Plasmodium* sporozoite inoculum and elucidating the
  efficiency with which malaria parasites progress through the mosquito.
  *Nature Communications* 15:748.
  <https://doi.org/10.1038/s41467-024-44962-4>
- Kelleher J, Thornton KR, Ashander J, Ralph PL (2018). Efficient
  pedigree recording for fast population genetics simulation. *PLOS
  Computational Biology* 14(11):e1006581.
  <https://doi.org/10.1371/journal.pcbi.1006581>
- Koepfli C, Colborn KL, Kiniboro B, Lin E, Speed TP, Siba PM, et
  al. (2013). A high force of *Plasmodium vivax* blood-stage infection
  drives the rapid acquisition of immunity in Papua New Guinean
  children. *PLoS Neglected Tropical Diseases* 7(9):e2403.
  <https://doi.org/10.1371/journal.pntd.0002403>
- Koepfli C, Nguitragool W, de Almeida ACG, Kuehn A, Waltmann A,
  Kattenberg E, et al. (2021). Identification of the asymptomatic
  *Plasmodium falciparum* and *Plasmodium vivax* gametocyte reservoir
  under different transmission intensities. *PLOS Neglected Tropical
  Diseases* 15(8):e0009672.
  <https://doi.org/10.1371/journal.pntd.0009672>
- Leslie T, Mayan I, Mohammed N, Erasmus P, Kolaczinski J, Whitty CJM,
  et al. (2008). A randomised trial of an eight-week, once weekly
  primaquine regimen to prevent relapse of *Plasmodium vivax* in
  Northwest Frontier Province, Pakistan. *PLoS ONE* 3(8):e2861.
  <https://doi.org/10.1371/journal.pone.0002861>
- Mehra S, Taylor PG, McCaw JM, Flegg JA (2024a). A hybrid transmission
  model for *Plasmodium vivax* accounting for superinfection, immunity
  and the hypnozoite reservoir. *Journal of Mathematical Biology* 89:7.
  <https://doi.org/10.1007/s00285-024-02088-7>
- Mehra S, Nosten F, Luxemburger C, White NJ, Watson JA (2024b).
  Modeling the within-host dynamics of *Plasmodium vivax* hypnozoite
  activation: an analysis of the SPf66 vaccine trial. *Proceedings of
  the National Academy of Sciences* 121(51):e2401024121.
  <https://doi.org/10.1073/pnas.2401024121>
- Mehra S, McCaw JM, Taylor PG (2024c). Superinfection and the
  hypnozoite reservoir for *Plasmodium vivax*: a general framework.
  *Journal of Mathematical Biology* 88:7.
  <https://doi.org/10.1007/s00285-023-02014-3>
- Mehra S, Taylor PG (2026). Superinfection and the hypnozoite reservoir
  for *Plasmodium vivax*: a multitype branching process approximation.
  *Journal of Mathematical Biology* 93:6.
  <https://doi.org/10.1007/s00285-026-02356-8>
- Miura K, Swihart BJ, Fay MP, Kumpitak C, Kiattibutr K, Sattabongkot J,
  et al. (2020). Evaluation and modeling of direct membrane-feeding
  assay with *Plasmodium vivax* to support development of transmission
  blocking vaccines. *Scientific Reports* 10:12569.
  <https://doi.org/10.1038/s41598-020-69513-x>
- Nacher M, Stefani A, Basurko C, Lemonnier D, Djossou F, Demar M, et
  al. (2013). The burden of *Plasmodium vivax* relapses in an Amerindian
  village in French Guiana. *Malaria Journal* 12:367.
  <https://doi.org/10.1186/1475-2875-12-367>
- Nkhoma SC, Trevino SG, Gorena KM, Nair S, Khoswe S, Jett C, et
  al. (2020). Co-transmission of related malaria parasite lineages
  shapes within-host parasite diversity. *Cell Host & Microbe*
  27(1):93–103. <https://doi.org/10.1016/j.chom.2019.12.001>
- Quah YW, Waltmann A, Karl S, White MT, Vahi V, Darcy A, et al. (2019).
  Molecular epidemiology of residual *Plasmodium vivax* transmission in
  a paediatric cohort in Solomon Islands. *Malaria Journal* 18:106.
  <https://doi.org/10.1186/s12936-019-2727-9>
- Robinson LJ, Wampfler R, Betuela I, Karl S, White MT, Li Wai Suen CSN,
  et al. (2015). Strategies for understanding and reducing the
  *Plasmodium vivax* and *Plasmodium ovale* hypnozoite reservoir in
  Papua New Guinean children: a randomised placebo-controlled trial and
  mathematical model. *PLOS Medicine* 12(10):e1001891.
  <https://doi.org/10.1371/journal.pmed.1001891>
- Ross A, Koepfli C, Schoepflin S, Timinao L, Siba P, Smith T, et
  al. (2016). The incidence and differential seasonal patterns of
  *Plasmodium vivax* primary infections and relapses in a cohort of
  children in Papua New Guinea. *PLOS Neglected Tropical Diseases*
  10(5):e0004582. <https://doi.org/10.1371/journal.pntd.0004582>
- Ross A, Koepfli C, Timinao L, Hardy D, Thüring T, Loeffel M, et
  al. (2025). The probability of *Plasmodium vivax* acute illness
  following primary infection and relapse in Papua New Guinea. *PLOS
  Neglected Tropical Diseases* 19(10):e0013567.
  <https://doi.org/10.1371/journal.pntd.0013567>
- Suarez-Salazar D, Corredor V, Santos-Vega M (2026). From low to high
  transmission: diversity-dependent responses of *Plasmodium falciparum*
  population structure to transmission intensity. *bioRxiv* preprint,
  not peer reviewed. <https://doi.org/10.64898/2026.04.07.717068>. Code:
  <https://github.com/dsuarez-s/PlasmoEpiGen>
- Taylor AR, Watson JA, Chu CS, Puaprasert K, Duanguppama J, Day NPJ, et
  al. (2019). Resolving the cause of recurrent *Plasmodium vivax*
  malaria probabilistically. *Nature Communications* 10:5595.
  <https://doi.org/10.1038/s41467-019-13412-x>
- Vantaux A, Péneau J, Cooper CA, Kyle DE, Witkowski B, Maher SP (2022).
  Liver-stage fate determination in *Plasmodium vivax* parasites:
  characterization of schizont growth and hypnozoite fating from patient
  isolates. *Frontiers in Microbiology* 13:976606.
  <https://doi.org/10.3389/fmicb.2022.976606>
- Watson OJ, Okell LC, Hellewell J, Slater HC, Unwin HJT, Omedo I, et
  al. (2021). Evaluating the performance of malaria genetics for
  inferring changes in transmission intensity using transmission
  modeling. *Molecular Biology and Evolution* 38(1):274-289.
  <https://doi.org/10.1093/molbev/msaa225>. Code:
  <https://github.com/OJWatson/magenta>
- White MT, Karl S, Battle KE, Hay SI, Mueller I, Ghani AC (2014).
  Modelling the contribution of the hypnozoite reservoir to *Plasmodium
  vivax* transmission. *eLife* 3:e04692.
  <https://doi.org/10.7554/eLife.04692>
- White MT, Shirreff G, Karl S, Ghani AC, Mueller I (2016). Variation in
  relapse frequency and the transmission potential of *Plasmodium vivax*
  malaria. *Proceedings of the Royal Society B* 283:20160048.
  <https://doi.org/10.1098/rspb.2016.0048>
- White MT, Walker P, Karl S, Hetzel MW, Freeman T, Waltmann A, et
  al. (2018). Mathematical modelling of the impact of expanding levels
  of malaria control interventions on *Plasmodium vivax*. *Nature
  Communications* 9:3300. <https://doi.org/10.1038/s41467-018-05860-8>
- Wong W, Wenger EA, Hartl DL, Wirth DF (2018). Modeling the genetic
  relatedness of *Plasmodium falciparum* parasites following meiotic
  recombination and cotransmission. *PLOS Computational Biology*
  14(1):e1005923. <https://doi.org/10.1371/journal.pcbi.1005923>
- Zhong D, Lo E, Wang X, Yewhalaw D, Zhou G, Atieli HE, et al. (2018).
  Multiplicity and molecular epidemiology of *Plasmodium vivax* and
  *Plasmodium falciparum* infections in East Africa. *Malaria Journal*
  17:185. <https://doi.org/10.1186/s12936-018-2337-y>

Software named in this document, without a paper cited here: EMOD
(<https://github.com/EMOD-Hub/EMOD>), PlasmoSim
(<https://github.com/mrc-ide/PlasmoSim>), recombuddy
(<https://github.com/PlasmoGenEpi/recombuddy>), SIMPLEGEN
(<https://github.com/mrc-ide/SIMPLEGEN>) and krsim, which has neither
yet. tskit’s documentation is at <https://tskit.dev>.
