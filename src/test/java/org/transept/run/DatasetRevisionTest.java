package org.transept.run;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.transept.algorithm.AlgorithmConfiguration;
import org.transept.io.ThreeLineTopologyReader;
import org.transept.model.ProteinSet;
import org.transept.structure.MappingPolicy;
import org.transept.testing.SyntheticDataset;

@DisplayName("Unit tests for class DatasetRevision")
class DatasetRevisionTest {

  private static final String DISTANCES = "distances/prot2_synth";
  private static final String HASH = "[0-9a-f]{64}";

  @TempDir Path directory;

  private Path dataRoot;

  @BeforeEach
  void setUp() throws IOException {
    dataRoot = SyntheticDataset.write(directory.resolve("first"));
  }

  private DatasetRevision read(Path root) throws IOException {
    RunConfiguration configuration =
        new RunConfiguration(
            root,
            SyntheticDataset.NAME,
            List.of("left"),
            directory.resolve("out"),
            1L,
            AlgorithmConfiguration.withDefaults(100, 10, 1),
            MappingPolicy.VERIFIED,
            15f,
            10);
    ProteinSet proteins = new ThreeLineTopologyReader().read(configuration.topologyFile());
    return DatasetRevision.read(configuration, proteins);
  }

  @Nested
  @DisplayName("When computing the revision")
  class Computing {

    @Test
    @DisplayName("given the same inputs, when read twice, then the revisions are equal")
    void givenSameInputs_whenReadTwice_thenRevisionsAreEqual() throws IOException {
      // Act
      DatasetRevision first = read(dataRoot);
      DatasetRevision second = read(dataRoot);

      // Assert
      assertEquals(first, second);
      assertTrue(first.sha256().matches(HASH), first.sha256());
    }

    @Test
    @DisplayName("given the same files in another directory, when read, then the digest is equal")
    void givenSameFilesElsewhere_whenRead_thenDigestIsEqual() throws IOException {
      // Arrange
      Path elsewhere = SyntheticDataset.write(directory.resolve("second").resolve("deeper"));

      // Act & Assert
      assertEquals(read(dataRoot).sha256(), read(elsewhere).sha256());
    }

    @Test
    @DisplayName("given a changed distance matrix, when read, then only its entry changes")
    void givenChangedDistanceMatrix_whenRead_thenOnlyItsEntryChanges() throws IOException {
      // Arrange
      DatasetRevision before = read(dataRoot);
      Path matrix = dataRoot.resolve("distances").resolve("synthetic").resolve("prot2_synth_D.csv");
      Files.writeString(matrix, Files.readString(matrix) + "\n");

      // Act
      DatasetRevision after = read(dataRoot);

      // Assert
      assertNotEquals(before.sha256(), after.sha256());
      List<String> changed = new ArrayList<>();
      before.files().forEach((role, hash) -> {
        if (!hash.equals(after.files().get(role))) {
          changed.add(role);
        }
      });
      assertEquals(List.of(DISTANCES), changed);
    }
  }

  @Nested
  @DisplayName("When an input is optional")
  class OptionalInputs {

    @Test
    @DisplayName("given no reference alignment, when read, then its entry is a dash")
    void givenNoReference_whenRead_thenEntryIsDash() throws IOException {
      // Act
      Map<String, String> files = read(dataRoot).files();

      // Assert
      assertEquals("-", files.get("reference"));
    }

    @Test
    @DisplayName("given a reference alignment, when read, then it is hashed and changes digest")
    void givenReference_whenRead_thenItIsHashedAndChangesTheDigest() throws IOException {
      // Arrange
      String without = read(dataRoot).sha256();
      Path reference = Files.createDirectories(dataRoot.resolve("reference_alignments"));
      Files.writeString(reference.resolve("synthetic.fasta"), ">prot0_synth\nMKT\n");

      // Act
      DatasetRevision with = read(dataRoot);

      // Assert
      assertTrue(with.files().get("reference").matches(HASH), with.files().get("reference"));
      assertNotEquals(without, with.sha256());
    }

    @Test
    @DisplayName("given a v2 reference, when read, then its content is hashed")
    void givenV2Reference_whenRead_thenContentIsHashed() throws IOException {
      String content = ">prot0_synth\nMKT\n";
      Path folder = Files.createDirectories(dataRoot.resolve("GPCRdb_reference_alignments"));
      Files.writeString(folder.resolve("synthetic.fasta"), content);

      DatasetRevision actual = read(dataRoot);

      Path legacy = Files.createDirectories(dataRoot.resolve("reference_alignments"));
      Files.writeString(legacy.resolve("synthetic.fasta"), content);
      assertEquals(actual, read(dataRoot));

      Files.writeString(legacy.resolve("synthetic.fasta"), content + "\n");
      assertNotEquals(actual.sha256(), read(dataRoot).sha256());
    }

    @Test
    @DisplayName("given a missing PDB file, when read, then its entry is a dash")
    void givenMissingPdb_whenRead_thenEntryIsDash() throws IOException {
      // Arrange
      Path pdbs = dataRoot.resolve("alphafold_pdb").resolve(SyntheticDataset.NAME);
      Files.delete(pdbs.resolve("prot0_synth.pdb"));

      // Act
      Map<String, String> files = read(dataRoot).files();

      // Assert
      assertEquals("-", files.get("pdb/prot0_synth"));
      assertTrue(files.get("pdb/prot1_synth").matches(HASH));
    }
  }

  @Nested
  @DisplayName("When writing the revision")
  class Writing {

    @Test
    @DisplayName("given a revision, when converted to a map, then it has format and sorted roles")
    void givenRevision_whenConvertedToMap_thenItHasTheFormatAndSortedRoles() throws IOException {
      // Arrange
      DatasetRevision revision = read(dataRoot);

      // Act
      Map<String, Object> map = revision.toMap();

      // Assert
      assertEquals("transept-dataset-v1", map.get("format"));
      assertEquals(revision.sha256(), map.get("sha256"));
      @SuppressWarnings("unchecked")
      Map<String, String> files = (Map<String, String>) map.get("files");
      assertEquals(new TreeSet<>(files.keySet()).stream().toList(), List.copyOf(files.keySet()));
      assertEquals(1 + 1 + 3 * 5, files.size());
    }
  }
}
