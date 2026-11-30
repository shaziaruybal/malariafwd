# Notes for developers

This page is for anyone who changes the model script
(`inst/slim/malariafwd_vivax.slim`) or the package’s R code. It lists
the traps that are easy to fall into. If you only want to read a run’s
tree sequence with tskit, the help page
[`?trees_path`](https://shaziaruybal.github.io/malariafwd/reference/trees_path.md)
has what you need. The [model
description](https://shaziaruybal.github.io/malariafwd/MODEL_DESCRIPTION.html)
says what the model does, and [design
decisions](https://shaziaruybal.github.io/malariafwd/DECISIONS.html) say
why.

## The model script

**Eidos scoping.** A plain assignment to a global inside a callback or
function creates a local. Use `defineGlobal()`. The trap is silent: a
list filled this way inside a callback never reaches `early()`, which is
why `RECRUD_RETIRE`, the genomes a recrudescence replaces, is kept with
`defineGlobal()`. A hypnozoite batch is retired differently, by setting
its own count to 0: a batch that runs out in `reproduction()` is killed
by the cleanup at the top of the same day’s `early()`, since
`killIndividuals()` cannot run in `reproduction()`, and one emptied by
radical cure, which runs later in `early()`, goes at the next day’s
cleanup and is skipped until then. The validation suite’s over-draw
check
([validation](https://shaziaruybal.github.io/malariafwd/VALIDATION.html))
watches for a batch left unretired, which would keep activating after it
had run out.

**Integer and float spellings.** `-d X=0` makes an Eidos integer and
`-d X=0.0` a float, and Eidos will not mix the two in some places
([`rbinom()`](https://rdrr.io/r/stats/Binomial.html), `seqLen()`,
subsetting, a tick range). The model converts a parameter to the type it
needs where it uses it there (`asInteger()`, `asFloat()`), and
`initialize()` checks each parameter’s type and range (D43), so a run
started with `slim -d` takes either spelling. A new parameter must be
converted at each such use (a constant given with `-d` cannot be
redefined in `initialize()`). R writes every float with a decimal point.

**Creating an import.** Outside `reproduction()`, `addSubpop()` is the
only way to create a genome, as it is for the founder lineages on day 1.
The day’s imports that take are created together in one scratch
subpopulation and moved into their hosts with `takeMigrants()`, which
keeps the pedigree id, the tag and every stored value, and the scratch
subpopulation is removed in the same callback. SLiM refuses to clone a
genome created the same day, and two genomes from `addSubpop()` are
unrelated roots, so an import’s batch is cloned from its primary in the
next day’s `reproduction()` (D38). In the tree sequence the imported
genome’s node keeps the scratch subpopulation as its population, so a
node’s population does not name an import’s host; nothing in the package
reads node populations.

**Iterating `NULL`.** A `for` loop over a zero-length vector runs no
iteration, and the model relies on that, but a loop over `NULL` is an
error: guard anything that can be `NULL`.

## Reading the tree sequence

New tskit code, in the package or outside it, must filter out SLiM’s
vacant nodes, treat the genealogy as a forest, and merge tskit’s
segments and cut them at the chromosome junctions.
[`?trees_path`](https://shaziaruybal.github.io/malariafwd/reference/trees_path.md)
explains each of these, and how to paint alleles with tskit.

## The package’s R code

**Chromosome-aware joins.** When splitting IBD segments by chromosome,
split each segment on its own: a whole-group comparison against the
14-row chromosome table silently recycles for pairs with more than one
segment.
