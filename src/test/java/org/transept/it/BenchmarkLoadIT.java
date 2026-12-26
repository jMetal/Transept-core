package org.transept.it;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.transept.algorithm.AlgorithmConfiguration;
import org.transept.run.Experiment;
import org.transept.run.RunConfiguration;
import org.transept.structure.MappingPolicy;

/**
 * Loads datasets of the benchmark with the checks that run before the search. Set {@code
 * GPCR_DATASET} to the {@code GPCRdb} directory of Dataset_Structural_GPCRs.
 */
@DisplayName("Integration tests: loading the datasets of the benchmark")
class BenchmarkLoadIT {

  private static final int HASH_LENGTH = 64;

  @TempDir Path directory;

  /**
   * {@code classB2} is there on purpose: its GPCRdb reference alignment truncates a protein, and a
   * run does not use the reference.
   */
  @ParameterizedTest
  @ValueSource(
      strings = {"classB2", "classB2_19", "classC", "classF", "classA_001_19", "classT2_19"})
  @DisplayName("given a dataset of the benchmark, when loading it, then its inputs are accepted")
  void givenBenchmarkDataset_whenLoadingIt_thenItsInputsAreAccepted(String dataset)
      throws IOException {
    // Arrange
    String root = System.getenv("GPCR_DATASET");
    assumeTrue(root != null && Files.isDirectory(Path.of(root)), "GPCR_DATASET not set");
    RunConfiguration configuration =
        new RunConfiguration(
            Path.of(root),
            dataset,
            List.of("mafft"),
            directory.resolve("run"),
            1L,
            AlgorithmConfiguration.withDefaults(100, 20, 1),
            MappingPolicy.VERIFIED,
            15f,
            50);

    // Act
    Experiment experiment = Experiment.load(configuration);

    // Assert
    assertTrue(experiment.seeds().stream().anyMatch(seed -> seed.method().equals("mafft")));
    assertTrue(experiment.seeds().stream().allMatch(seed -> seed.origin().equals("file")));
    assertEquals(experiment.seeds().size(),
        experiment.seedAlignments().stream().map(msa -> msa.rows()).distinct().count());
    assertTrue(experiment.structures().usableCount() >= 2);
    assertEquals(HASH_LENGTH, experiment.datasetRevision().sha256().length());
  }
}
