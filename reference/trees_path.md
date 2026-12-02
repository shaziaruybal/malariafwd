# Path to a run's tree-sequence file

`plasmo.trees` holds the genealogy of every parasite genome of a run as
a tskit tree sequence. The package's IBD, ARG and genotype functions
read it for you; use this path to read it with tskit yourself.

## Usage

``` r
trees_path(run)
```

## Arguments

- run:

  a run: a `vivax_run` (from
  [`run_sim()`](https://shaziaruybal.github.io/malariafwd/reference/run_sim.md)
  or
  [`load_run()`](https://shaziaruybal.github.io/malariafwd/reference/load_run.md))
  or the path of a run directory.

## Value

the path to `plasmo.trees`.

## Reading the tree sequence yourself

Four things to know when you read `plasmo.trees` with tskit directly:

- SLiM gives each genome two nodes: the genome itself (`is_vacant = [0]`
  in its metadata) and an isolated placeholder (`is_vacant = [1]`),
  which shares nothing with any genome. About half of `ts.samples()` are
  placeholders, so filter them out.

- The genealogy is a forest, i.e. each founder lineage and each import
  is an independent root, and most pairs never share an ancestor.
  tskit's branch-mode `divergence()` is therefore not a relatedness
  measure here, and a time to the most recent common ancestor (TMRCA)
  derived from it can come out older than the run. Use
  [`ibd_pairs()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_pairs.md)
  or
  [`arg_tmrca()`](https://shaziaruybal.github.io/malariafwd/reference/arg_tmrca.md)
  instead.

- The segments of tskit's
  [`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md)
  are pieces of paths through the trees: they depend on the samples the
  tree was simplified to, and a stretch can run across a chromosome
  junction. Merge abutting pieces with the same ancestor, and cut them
  at the junctions that
  [`chrom_map()`](https://shaziaruybal.github.io/malariafwd/reference/chrom_map.md)
  gives, before counting or drawing them.
  [`ibd_segments()`](https://shaziaruybal.github.io/malariafwd/reference/ibd_segments.md)
  does both.

- To paint alleles on the root genomes with tskit, simplify with
  `keep_input_roots=True` (otherwise the roots are the most recent
  common ancestors of the genomes kept, and change with them), give each
  mutation `metadata={"mutation_list": []}`, which SLiM's schema
  requires, and read `genotype_matrix(isolated_as_missing=False)`. By
  default a genome alone under its root genome, such as an import that
  infected none of the genomes kept, reads as missing wherever its root
  genome is REF.
  [`simulate_genotypes()`](https://shaziaruybal.github.io/malariafwd/reference/simulate_genotypes.md)
  does all of this for you.

A node's population does not name a host: an imported genome's node
keeps the temporary population the genome was created in.

## See also

[plasmo.trees](https://shaziaruybal.github.io/malariafwd/reference/malariafwd-outputs.md)

## Examples

``` r
trees_path(example_run())
#> [1] "/tmp/RtmpAgn5Vo/malariafwd-example-run-60b2e786/plasmo.trees"
file.exists(trees_path(example_run()))
#> [1] TRUE
```
