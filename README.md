# Transept core

_Multiobjective, structure-guided multiple sequence alignment of transmembrane proteins._

Transept core is the engine of [Transept](https://github.com/jMetal/Transept), a tool for
aligning transmembrane proteins such as G protein-coupled receptors (GPCRs). It is a Java command
line that can be used on its own or driven by the Transept graphical interface.

> **Version 0.9.** Options, output formats and defaults may still change before 1.0. Please report
> problems and suggestions in the [issues](https://github.com/jMetal/Transept-core/issues).

## What it does

Transept refines alignments produced by existing tools (MAFFT, Kalign, ClustalW...) or computed
internally with BioJava, using multiobjective evolutionary algorithms built on
[jMetal](https://github.com/jMetal/jMetal) and [Evolver](https://github.com/jMetal/Evolver).
Every solution is an alignment, scored by objectives that are maximised at the same time. None of
them uses a reference alignment:

| Objective | What it rewards |
| --- | --- |
| **SOPwTP** (topology-aware sum of pairs) | Residue pairs scored with PHAT when both residues are transmembrane (TM) and BLOSUM62 otherwise; affine gap penalties that are higher in TM regions (8/3) than elsewhere (3/1) |
| **lDDT** (structural consistency) | Superposition-free lDDT computed from AlphaFold2 Cα distance matrices (inclusion radius 15 Å): aligned residues should have the same local distances in every structure |
| **Coverage** (aligned-pair coverage) | Aligning residues at all: for every pair of proteins, the columns where both have a residue, relative to the shorter protein. The lDDT is a mean over the aligned residues, so it can rise by aligning fewer of them; the coverage counters that |

`--objectives` chooses the formulation:

| `--objectives` | Objectives | Algorithms |
| --- | --- | --- |
| `SOPWTP_LDDT` (default) | SOPwTP and lDDT | The multiobjective ones |
| `SOPWTP_LDDT_COVERAGE` (experimental) | SOPwTP, lDDT and coverage | The multiobjective ones |
| `LDDT` | lDDT alone | The genetic algorithms |

The random searches accept any of them.

The [metrics reference](docs/reference/metrics.md) defines the coverage precisely. No operator ever
separates two TM residues that were together, so the search never breaks a helix that the seed
alignments kept whole. The search returns alignments that trade sequence and structural
consistency (and, with three objectives, how much is aligned). Extract the non-dominated front from the returned population
or archive; see the [output reference](docs/reference/outputs.md).

Algorithms: NSGA-II (default), SPEA2 and a genetic algorithm, configurable through Evolver
parameter spaces, their asynchronous parallel variants, and NSGA-III, AGE-MOEA, SMS-EMOA,
MOEA/D, PAES and random search for comparison (`java -jar ... algorithms` lists them).

## Dataset preparation and reproducibility

The engine accepts custom transmembrane protein families as well as the GPCR benchmark.
The [custom dataset wizard in Transept](https://github.com/jMetal/Transept/blob/main/docs/reference/dataset-wizard.md)
can prepare validated datasets from protein FASTA, including topology, coordinates, distance
matrices and external seed alignments. For manual preparation, follow [T6](docs/tutorials/T6-your-own-dataset.md).

- **Automatic seed discovery:** `run` reads every FASTA in `precomputed/<dataset>/` in filename
  order. It rejects incompatible alignments and deduplicates valid ones after optional helix-gap
  repair. A single distinct seed is sufficient: mutated copies fill the initial population.
  BioJava internal seeds are used only when no precomputed FASTA files exist. If files exist but
  none is valid, the run fails. The legacy `--seeds` option is ignored.
- **Structural validation:** matrices must be complete, finite and nonnegative; a trailing comma
  after a complete row is accepted. PDB Cα residue numbers must agree with matrix indices.
  The search requires at least two usable structures and at least one seed with a comparable
  local structural contact. Unusable structures are reported, without removing their protein
  sequences from the alignment. Reference alignments are optional and are not parsed by `run`.
- **Dataset identity and provenance:** `run --dataset-id <UUID>` associates a run with a registered
  dataset. The engine writes the SHA-256 input revision (`datasetRevision`), individual seed
  hashes and their origin in `metadata.json`. It supports cross-output-root reuse of compatible
  internal seeds with `--internal-seeds-directory <path>`. Seed and run-directory publication
  uses atomic operations.
- **Mapping diagnostics:** `structures[].coverage` records mapped sequence-residue coverage;
  `tmStructuralCoverage` reports coverage of TM residues separately. New files omit the old
  `structuralCoverage` alias. Mapping coverage is distinct from the aligned-pair coverage objective.

See [command-line options](docs/reference/cli.md#run),
[output provenance](docs/reference/outputs.md) and [metrics](docs/reference/metrics.md)
for the exact contracts shared with the graphical interface.

## Getting started

Requirements: Java 21 or later.

Download or build the current `transept-core-0.9-jar-with-dependencies.jar` (see below).
The core repository does not bundle the benchmark; for the small demonstration you can use the
Retinal panel included in [Transept](https://github.com/jMetal/Transept) instead of downloading
the full dataset. With the repositories side by side:

```bash
java -jar target/transept-core-0.9-jar-with-dependencies.jar run \
  --data-root ../Transept/examples/Data \
  --dataset Retinal \
  --output-root results --run-id first --seed 1 \
  --max-evaluations 500 --population-size 20
```

The run writes alignments and objective values to `results/ejecuciones/Retinal/first/`.
For the full benchmark follow [Benchmark data](#benchmark-data).

### Building from source

Requirements: Java 21 and Maven 3.9+. Every dependency (jMetal 7.11, Evolver 2.6, BioJava,
picocli) is downloaded from Maven Central.

```bash
git clone https://github.com/jMetal/Transept-core.git && cd Transept-core
mvn clean package -DskipTests      # target/transept-core-0.9-jar-with-dependencies.jar
```

### As a dependency

Transept core is published in Maven Central as `org.uma.jmetal:transept-core`:

```xml
<dependency>
  <groupId>org.uma.jmetal</groupId>
  <artifactId>transept-core</artifactId>
  <version>0.9</version>
</dependency>
```

The jar with every dependency is built locally (`mvn package`) and is not published in Maven
Central.

### Command-line workflows

| Command | Purpose |
| --- | --- |
| `run` | Optimize a dataset from its automatically discovered seeds |
| `seeds` | Prepare reusable internal BioJava alignments |
| `algorithms` | Inspect available algorithms and parameter spaces |
| `baseline` | Evaluate seed alignments |
| `score` | Compare alignments with a supplied reference (not required for optimization) |
| `repair` | Move gaps out of transmembrane helices without optimization |

Use `java -jar ... <command> --help` and the [command-line reference](docs/reference/cli.md)
for all options, including custom dataset identity and seed-cache paths.

## Benchmark data

For the complete benchmark, download it separately from
[GitHub](https://github.com/TM-M2StructAlign/Dataset_Structural_GPCRs) or
[Zenodo v2.0.0](https://zenodo.org/records/25472224) (approximately 621 MB for the archived ZIP).
Version 2.0.0 includes 316 unique full-sequence GPCRs across 15 biological panels and 28
active/inactive state-specific datasets (14 paired panels), for 43 dataset directories in total. For reproducible experiments use the
archived version; later changes to alignment files on GitHub are not part of that archive.

```bash
git clone --branch v2.0.0 --depth 1 https://github.com/TM-M2StructAlign/Dataset_Structural_GPCRs.git
```

Alternatively, download and extract the ZIP from [Zenodo](https://zenodo.org/records/25472224).
For newer, unarchived changes, use the live `master` branch instead:

```bash
git -C Dataset_Structural_GPCRs fetch origin master:refs/remotes/origin/master
git -C Dataset_Structural_GPCRs switch --track origin/master  # first time
git -C Dataset_Structural_GPCRs pull --ff-only
```

The data root in v2.0.0 is `Dataset_Structural_GPCRs/Data/` (not the v1.0.0 `GPCRdb/` folder).
It contains:

| Path relative to `Data/` | Contents |
| --- | --- |
| `sequences/fasta/` | Unaligned receptor sequences |
| `sequences/tmregions/` | Three-line transmembrane topologies |
| `alphafold_pdb/<dataset>/` | Protein structures |
| `distances/<dataset>/` | C-alpha distance matrices and residue indices |
| `precomputed/<dataset>/` | Candidate seed FASTA alignments, discovered automatically |
| `GPCRdb_reference_alignments/<dataset>.fasta` | Optional reference for evaluation |

The existing `reference_alignments/<dataset>.fasta` path remains supported for custom and legacy
datasets and takes precedence if both reference files exist.

From the Transept-core directory (with the benchmark cloned alongside it), use:

```bash
java -jar target/transept-core-0.9-jar-with-dependencies.jar run \
  --data-root ../Dataset_Structural_GPCRs/Data --dataset Retinal \
  --output-root results --run-id benchmark-01 --seed 1 \
  --max-evaluations 500 --population-size 20
```

The smaller included GUI example needs no full benchmark download. For custom data see
[T6](docs/tutorials/T6-your-own-dataset.md). Historical tutorial experiments use
[v1.0.0](https://doi.org/10.5281/zenodo.23243974) and its `GPCRdb/` layout; their numerical
results should not be interpreted as v2.0.0 results.

### Dataset reference

The GPCR structural benchmark used in Transept is described in:

> Zambrano-Vega, C., Cedeño-Muñoz, J., & Nebro, A. J. (2026). A Curated Dataset of Human GPCR
> Sequences, Predicted Structures, Transmembrane Topologies, and Reference Alignments for
> Structural Bioinformatics. *Data in Brief*. Accepted for publication (in press).
>
> Manuscript ID: DIB-D-26-03030. Elsevier production reference: DIB 113570.

Cite the archived data separately:

> Cedeño-Muñoz, J., Zambrano-Vega, C., & Nebro, A. J. (2026). A Curated Dataset of Human GPCR
> Sequences, AlphaFold-Predicted Structures, Transmembrane Topologies, and Reference Alignments
> for Structural Bioinformatics (Version 2.0.0) [Dataset]. Zenodo.
> <https://doi.org/10.5281/zenodo.25472224>

Published December 21, 2026. Open dataset, CC BY 4.0 (respect the upstream data terms).
- [GitHub dataset repository](https://github.com/TM-M2StructAlign/Dataset_Structural_GPCRs)
- [Zenodo record (v2.0.0)](https://zenodo.org/records/25472224)
- [Persistent DOI](https://doi.org/10.5281/zenodo.25472224)

## Documentation

| Tutorial | What you will learn |
| --- | --- |
| [T1. First run in five minutes](docs/tutorials/T1-first-run.md) | Build, run on the smallest dataset, read the results, repeat a run exactly |
| [T2. Problem formulation, encoding and variation operators](docs/tutorials/T2-problem-formulation.md) | The objectives, the constraints, how alignments are encoded, and what every crossover and mutation does |
| [T3. A study with several seeds](docs/tutorials/T3-several-seeds.md) | Running several seeds, combining their fronts and choosing alignments from the combined front |
| [T4. Choosing an alignment and evaluating it against GPCRdb](docs/tutorials/T4-choosing-and-evaluating.md) | Reading the non-dominated alignments and comparing them with the GPCRdb reference alignments |
| [T5. Comparing algorithms and operators](docs/tutorials/T5-comparing-algorithms-and-operators.md) | Running configurations fairly, measuring them with quality indicators and paired tests |
| [T6. Using your own dataset](docs/tutorials/T6-your-own-dataset.md) | The input files a dataset needs and how to check that they are read correctly |
| [T7. Adding a variation operator](docs/tutorials/T7-adding-an-operator.md) | The rules every operator follows, its tests, and how to expose it in the command line |
| [T8. Repairing the gaps inside helices](docs/tutorials/T8-repairing-helix-gaps.md) | What the repair does, the `repair` command and the repair of the seeds, and how much it changes the aligners of the benchmark |

Reference: [command line](docs/reference/cli.md),
[configuring the algorithms](docs/reference/configuration.md),
[operators](docs/reference/operators.md), [output files](docs/reference/outputs.md) and
[metrics](docs/reference/metrics.md).

## Related publications

1. Cedeño-Muñoz, J., Zambrano-Vega, C., and Nebro, A. J. (2025). **TMP-M2Align: A Topology-Aware
   Multiobjective Approach to the Multiple Sequence Alignment of Transmembrane Proteins.**
   _Algorithms_, 18(10), 640. <https://doi.org/10.3390/a18100640>
2. GPCR benchmark v2.0.0 and the accepted *Data in Brief* article: see
   [Dataset reference](#dataset-reference).

## Development

- Read [AGENTS.md](AGENTS.md), [JAVA_CODING_GUIDELINES.md](JAVA_CODING_GUIDELINES.md) and
  [GIT_GUIDELINES.md](GIT_GUIDELINES.md).
- `mvn verify` enforces Google Java Style (Checkstyle) and 80 % line coverage.
- Integration tests that need the real dataset run only when `GPCR_DATASET` points to the
  benchmark directory. The existing historical real-data tests use the v1.0.0 `GPCRdb` layout.
- `scripts/slurm/` prepares and runs experimental campaigns on a Slurm cluster.

## Citation

If you use Transept core, please cite it as described in [CITATION.cff](CITATION.cff); GitHub also
shows it under "Cite this repository". The changes of every version are in
[CHANGELOG.md](CHANGELOG.md).

## License

Transept core is free software, distributed under the
[GNU General Public License v3.0](LICENSE).
