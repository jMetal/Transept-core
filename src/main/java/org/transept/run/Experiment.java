package org.transept.run;

import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.HexFormat;
import java.util.List;
import java.util.Optional;
import java.util.logging.Logger;
import org.transept.alignment.Msa;
import org.transept.io.FastaAlignmentReader;
import org.transept.io.FastaAlignmentWriter;
import org.transept.io.InvalidInputFileException;
import org.transept.io.ThreeLineTopologyReader;
import org.transept.model.ProteinSet;
import org.transept.operator.TmHelixRepair;
import org.transept.problem.StructuralMsaProblem;
import org.transept.seed.InternalSeedStore;
import org.transept.seed.InternalSeeds;
import org.transept.structure.ProteinStructures;
import org.transept.structure.StructureLoader;

/**
 * Input data of a run, loaded from a {@link RunConfiguration}: proteins, structures, problem and
 * seed alignments.
 *
 * @param problem problem with the configured objectives
 * @param structures structures and mapping report of every protein
 * @param seeds seed alignments, in the configured order
 * @param datasetRevision content revision of the common dataset inputs
 */
public record Experiment(
    StructuralMsaProblem problem, ProteinStructures structures, List<SeedAlignment> seeds,
    DatasetRevision datasetRevision) {

  private static final Logger LOGGER = Logger.getLogger(Experiment.class.getName());

  /** Directory of the run where the internal seeds are written. */
  public static final String INTERNAL_SEEDS_DIRECTORY = "seeds";

  /**
   * A seed alignment and its provenance.
   *
   * @param method tool that produced the alignment ({@code internal:<setting>} for the seeds
   *     computed by the tool)
   * @param file path of the FASTA file (for internal seeds, the copy written to the run directory)
   * @param sha256 hexadecimal SHA-256 of the file content
   * @param alignment the alignment, repaired if the configuration asks for it
   * @param repairedGapRuns gap runs moved out of the helices by the repair
   * @param origin {@code file} (an alignment of the dataset), {@code precomputed} (internal seed
   *     computed in advance) or {@code computed} (internal seed computed in the run)
   */
  public record SeedAlignment(
      String method, Path file, String sha256, Msa alignment, int repairedGapRuns,
      String origin) {}

  /**
   * Loads every input of a run.
   *
   * @param configuration run configuration
   * @return the loaded experiment
   * @throws IOException if a file cannot be read
   * @throws InvalidInputFileException if a file is missing or inconsistent; every configured
   *     seed must exist and match the proteins
   */
  public static Experiment load(RunConfiguration configuration) throws IOException {
    requireFile(configuration.topologyFile(), "topology file");
    final String topologyHash = sha256(configuration.topologyFile());
    ProteinSet proteins = new ThreeLineTopologyReader().read(configuration.topologyFile());
    final DatasetRevision revision = DatasetRevision.read(configuration, proteins);
    Path pdbDirectory = configuration.pdbDirectory();
    ProteinStructures structures =
        new StructureLoader(configuration.mappingPolicy())
            .load(
                proteins,
                configuration.distanceDirectory(),
                Files.isDirectory(pdbDirectory) ? Optional.of(pdbDirectory) : Optional.empty());
    if (structures.usableCount() < 2) {
      throw new InvalidInputFileException(
          "lDDT requires at least two usable protein structures; found "
              + structures.usableCount());
    }
    validateReference(configuration, proteins);
    List<SeedAlignment> seeds = loadSeeds(configuration, proteins);
    if (seeds.stream().noneMatch(seed ->
        structures.hasComparableContact(seed.alignment(), configuration.lddtCutoff()))) {
      throw new InvalidInputFileException("No seed contains a comparable local structural contact");
    }
    StructuralMsaProblem problem =
        new StructuralMsaProblem(
            configuration.dataset(),
            proteins,
            configuration
                .objectives()
                .create(proteins, structures, configuration.lddtCutoff()));
    if (!topologyHash.equals(revision.files().get("topology"))
        || !revision.equals(DatasetRevision.read(configuration, proteins))) {
      throw new InvalidInputFileException("Dataset inputs changed while loading the experiment");
    }
    return new Experiment(problem, structures, seeds, revision);
  }

  private static void validateReference(RunConfiguration configuration, ProteinSet proteins)
      throws IOException {
    Path reference = configuration.dataRoot().resolve("reference_alignments")
        .resolve(configuration.dataset() + ".fasta");
    if (Files.exists(reference)) {
      new FastaAlignmentReader().read(reference, proteins);
    }
  }

  /** Returns the seed alignments without provenance. */
  public List<Msa> seedAlignments() {
    return seeds.stream().map(SeedAlignment::alignment).toList();
  }

  private static List<SeedAlignment> loadSeeds(RunConfiguration configuration, ProteinSet proteins)
      throws IOException {
    FastaAlignmentReader reader = new FastaAlignmentReader();
    List<SeedAlignment> seeds = new ArrayList<>();
    for (String method : configuration.seedMethods()) {
      if (InternalSeeds.NAME.equals(method)) {
        seeds.addAll(internalSeeds(configuration, proteins));
        continue;
      }
      Path file =
          PrecomputedAlignments.find(
                  configuration.precomputedDirectory(), configuration.dataset(), method)
              .orElseThrow(
                  () ->
                      new InvalidInputFileException(
                          "No unique seed alignment of '" + method + "' in "
                              + configuration.precomputedDirectory()));
      String expectedHash = sha256(file);
      SeedAlignment loaded =
          seed(method, file, reader.read(file, proteins), "file", configuration.repairSeeds());
      if (!expectedHash.equals(loaded.sha256())) {
        throw new InvalidInputFileException("Seed changed while loading: " + file);
      }
      seeds.add(loaded);
    }
    return List.copyOf(seeds);
  }

  /**
   * Reads the precomputed internal seeds if they match the proteins; otherwise computes them and
   * writes them to {@code seeds/} of the run directory. Their aligner does not know the topology,
   * so they are always repaired.
   */
  private static List<SeedAlignment> internalSeeds(
      RunConfiguration configuration, ProteinSet proteins) throws IOException {
    if (configuration.internalSeedsDirectory() != null) {
      InternalSeedStore.Lookup lookup =
          InternalSeedStore.read(configuration.internalSeedsDirectory(), proteins);
      if (lookup.usable()) {
        List<SeedAlignment> seeds = new ArrayList<>();
        for (InternalSeedStore.StoredSeed stored : lookup.seeds()) {
          seeds.add(
              seed(InternalSeeds.NAME + ":" + stored.method(), stored.file(),
                  stored.alignment(), "precomputed", true));
        }
        return seeds;
      }
      LOGGER.info(() -> "Computing the internal seeds: " + lookup.problem());
    }
    Path directory = configuration.runDirectory().resolve(INTERNAL_SEEDS_DIRECTORY);
    Files.createDirectories(directory);
    List<SeedAlignment> seeds = new ArrayList<>();
    for (InternalSeeds.Seed generated : InternalSeeds.generate(proteins, InternalSeeds.MAX_SEEDS)) {
      Path file = directory.resolve(generated.method() + ".fasta");
      new FastaAlignmentWriter().write(generated.alignment(), file);
      seeds.add(
          seed(InternalSeeds.NAME + ":" + generated.method(), file,
              generated.alignment(), "computed", true));
    }
    return seeds;
  }

  private static SeedAlignment seed(
      String method, Path file, Msa alignment, String origin, boolean repair) throws IOException {
    if (!repair) {
      return new SeedAlignment(method, file, sha256(file), alignment, 0, origin);
    }
    TmHelixRepair.Result repaired = TmHelixRepair.repair(alignment);
    return new SeedAlignment(
        method, file, sha256(file), repaired.alignment(), repaired.movedRuns(), origin);
  }

  private static void requireFile(Path file, String description) {
    if (!Files.isRegularFile(file)) {
      throw new InvalidInputFileException("Missing " + description + ": " + file);
    }
  }

  /**
   * Computes the SHA-256 digest of a file.
   *
   * @param file file to hash
   * @return lower-case hexadecimal digest
   * @throws IOException if the file cannot be read
   */
  public static String sha256(Path file) throws IOException {
    try (InputStream input = Files.newInputStream(file)) {
      MessageDigest digest = MessageDigest.getInstance("SHA-256");
      byte[] buffer = new byte[8192];
      int read = input.read(buffer);
      while (read >= 0) {
        digest.update(buffer, 0, read);
        read = input.read(buffer);
      }
      return HexFormat.of().formatHex(digest.digest());
    } catch (NoSuchAlgorithmException exception) {
      throw new IllegalStateException("SHA-256 is not available", exception);
    }
  }
}
