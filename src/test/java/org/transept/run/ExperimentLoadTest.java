package org.transept.run;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.transept.algorithm.AlgorithmConfiguration;
import org.transept.io.InvalidInputFileException;
import org.transept.io.ThreeLineTopologyReader;
import org.transept.structure.MappingPolicy;
import org.transept.testing.SyntheticDataset;

@DisplayName("Unit tests for the checks of Experiment.load")
class ExperimentLoadTest {

  @TempDir Path directory;

  private Path dataRoot;

  @BeforeEach
  void setUp() throws IOException {
    dataRoot = SyntheticDataset.write(directory.resolve("GPCRdb"));
  }

  private RunConfiguration configuration(float cutoff) {
    return new RunConfiguration(
        dataRoot,
        SyntheticDataset.NAME,
        List.of("left", "right"),
        directory.resolve("out"),
        1L,
        AlgorithmConfiguration.withDefaults(100, 10, 1),
        MappingPolicy.VERIFIED,
        cutoff,
        10);
  }

  @Test
  @DisplayName("given a valid dataset, when loading, then the experiment keeps its revision")
  void givenValidDataset_whenLoading_thenTheExperimentKeepsItsRevision() throws IOException {
    // Arrange
    RunConfiguration configuration = configuration(15f);

    // Act
    Experiment experiment = Experiment.load(configuration);

    // Assert
    var proteins = new ThreeLineTopologyReader().read(configuration.topologyFile());
    assertEquals(DatasetRevision.read(configuration, proteins), experiment.datasetRevision());
    assertEquals(2, experiment.seedAlignments().size());
  }

  @Test
  @DisplayName("given a reference with a truncated protein, when loading, then it is not read")
  void givenReferenceWithTruncatedProtein_whenLoading_thenItIsNotRead() throws IOException {
    // Arrange: the row of the first protein is shorter than its sequence
    Path reference = Files.createDirectories(dataRoot.resolve("reference_alignments"));
    Files.writeString(reference.resolve("synthetic.fasta"), ">prot0_synth\nMKT\n");

    // Act
    Experiment experiment = Experiment.load(configuration(15f));

    // Assert
    assertEquals(2, experiment.seedAlignments().size());
    assertTrue(experiment.datasetRevision().files().get("reference").matches("[0-9a-f]{64}"));
  }

  @Test
  @DisplayName("given a single usable structure, when loading, then the input is rejected")
  void givenSingleUsableStructure_whenLoading_thenTheInputIsRejected() throws IOException {
    // Arrange: only the first protein keeps its structure files
    Path distances = dataRoot.resolve("distances").resolve(SyntheticDataset.NAME);
    for (int protein = 1; protein < 5; protein++) {
      Files.delete(distances.resolve("prot" + protein + "_synth_D.csv"));
    }

    // Act
    var exception =
        assertThrows(InvalidInputFileException.class, () -> Experiment.load(configuration(15f)));

    // Assert
    assertTrue(exception.getMessage().contains("at least two usable"), exception.getMessage());
  }

  @Test
  @DisplayName("given a cutoff shorter than any distance, when loading, then seeds are rejected")
  void givenCutoffShorterThanAnyDistance_whenLoading_thenTheSeedsAreRejected() {
    // Act
    var exception =
        assertThrows(InvalidInputFileException.class, () -> Experiment.load(configuration(0.5f)));

    // Assert
    assertTrue(exception.getMessage().contains("comparable local structural contact"));
  }

  @Test
  @DisplayName("given an invalid distance matrix, when loading, then the protein has no structure")
  void givenInvalidDistanceMatrix_whenLoading_thenTheProteinHasNoStructure() throws IOException {
    // Arrange
    Path distances = dataRoot.resolve("distances").resolve(SyntheticDataset.NAME);
    Path matrix = distances.resolve("prot3_synth_D.csv");
    Files.writeString(matrix, Files.readString(matrix).replaceFirst("\\d", "-1"));

    // Act
    Experiment experiment = Experiment.load(configuration(15f));

    // Assert
    assertEquals(List.of("prot3_synth"), experiment.structures().proteinsWithoutStructure());
  }
}
