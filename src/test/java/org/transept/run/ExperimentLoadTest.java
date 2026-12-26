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
    assertEquals(SyntheticDataset.SEED_METHODS,
        experiment.seeds().stream().map(Experiment.SeedAlignment::method).toList());
  }

  @Test
  @DisplayName("given mixed files, when loading, then only distinct valid FASTA files remain")
  void givenMixedFiles_whenLoading_thenOnlyDistinctValidFilesRemain() throws IOException {
    // Arrange: add a column of gaps to an otherwise identical seed.
    var configuration = configuration(15f);
    Path folder = configuration.precomputedDirectory();
    Path left = folder.resolve("left_synthetic.fasta");
    var padded = Files.readAllLines(left).stream()
        .map(line -> line.startsWith(">") ? line : line + "-").toList();
    Files.write(folder.resolve("z_padded.fasta"), padded);
    Files.copy(left, folder.resolve("z_duplicate.fasta"));
    Files.writeString(folder.resolve("bad.fasta"), ">prot0_synth\nAAA\n");
    Files.move(folder.resolve("true_synthetic.fasta"), folder.resolve("unlisted.FASTA"));

    // Act
    Experiment experiment = Experiment.load(configuration);

    // Assert
    assertEquals(List.of("left", "right", "unlisted"),
        experiment.seeds().stream().map(Experiment.SeedAlignment::method).toList());
    assertTrue(experiment.seeds().stream().allMatch(seed -> seed.origin().equals("file")));
    assertEquals(Experiment.sha256(left), experiment.seeds().getFirst().sha256());
  }

  @Test
  @DisplayName("given a reference replaced by same-length bytes, when loading, then it is detected")
  void givenReplacedReference_whenLoading_thenTheRevisionChangeIsDetected() throws IOException {
    // Arrange
    var configuration = configuration(15f);
    Path reference = Files.createDirectories(dataRoot.resolve("reference_alignments"))
        .resolve(SyntheticDataset.NAME + ".fasta");
    Files.writeString(reference, ">p\nAAA\n");
    var time = Files.getLastModifiedTime(reference);
    var proteins = new ThreeLineTopologyReader().read(configuration.topologyFile());
    var revision = DatasetRevision.read(configuration, proteins);
    String hash = Experiment.sha256(configuration.topologyFile());

    // Act
    Files.writeString(reference, ">p\nACA\n");
    Files.setLastModifiedTime(reference, time);
    var error = assertThrows(InvalidInputFileException.class,
        () -> Experiment.loadAfterTopology(configuration, proteins, hash, revision));

    // Assert
    assertEquals("Dataset inputs changed while loading the experiment", error.getMessage());
  }

  @Test
  @DisplayName("given a matrix removed during loading, when loading, then the change is detected")
  void givenDeletedMatrix_whenLoading_thenTheRevisionChangeIsDetected() throws IOException {
    // Arrange
    var configuration = configuration(15f);
    var proteins = new ThreeLineTopologyReader().read(configuration.topologyFile());
    var revision = DatasetRevision.read(configuration, proteins);
    String hash = Experiment.sha256(configuration.topologyFile());

    // Act
    Files.delete(configuration.distanceDirectory().resolve("prot3_synth_D.csv"));
    var error = assertThrows(InvalidInputFileException.class,
        () -> Experiment.loadAfterTopology(configuration, proteins, hash, revision));

    // Assert
    assertEquals("Dataset inputs changed while loading the experiment", error.getMessage());
  }

  @Test
  @DisplayName("given a changed topology, when reading the revision, then the stale proteins fail")
  void givenChangedTopology_whenReadingRevision_thenTheOriginalHashIsChecked() throws IOException {
    // Arrange
    var configuration = configuration(15f);
    Path topology = configuration.topologyFile();
    String hash = Experiment.sha256(topology);
    var proteins = new ThreeLineTopologyReader().read(topology);

    // Act
    Files.writeString(topology, Files.readString(topology) + "\n");
    var revision = DatasetRevision.read(configuration, proteins);
    var error = assertThrows(InvalidInputFileException.class,
        () -> Experiment.loadAfterTopology(configuration, proteins, hash, revision));

    // Assert
    assertEquals("Dataset inputs changed while loading the experiment", error.getMessage());
  }

  @Test
  @DisplayName("given a truncated reference, when loading, then it is hashed without parsing")
  void givenTruncatedReference_whenLoading_thenItIsHashedWithoutParsing() throws IOException {
    // Arrange: the row of the first protein is shorter than its sequence
    Path reference = Files.createDirectories(dataRoot.resolve("reference_alignments"));
    Files.writeString(reference.resolve("synthetic.fasta"), ">prot0_synth\nMKT\n");

    // Act
    Experiment experiment = Experiment.load(configuration(15f));

    // Assert
    assertEquals(SyntheticDataset.SEED_METHODS,
        experiment.seeds().stream().map(Experiment.SeedAlignment::method).toList());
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
