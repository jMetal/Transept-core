package org.transept.cli;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTimeoutPreemptively;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Duration;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.transept.algorithm.AlgorithmType;
import org.transept.algorithm.MutationType;
import org.transept.algorithm.StopRequest;
import org.transept.run.BaselineScorer.BaselineScore;
import org.transept.testing.SyntheticDataset;

@DisplayName("Unit tests for the command-line interface")
class CliTest {

  @TempDir Path directory;

  private Path dataRoot;
  private Path outputRoot;
  private PrintStream originalOut;
  private PrintStream originalErr;
  private ByteArrayOutputStream errors;

  @BeforeEach
  void setUp() throws IOException {
    dataRoot = SyntheticDataset.write(directory.resolve("GPCRdb"));
    outputRoot = directory.resolve("results");
    // What the commands print is kept out of the build log; the errors can be checked
    originalOut = System.out;
    originalErr = System.err;
    errors = new ByteArrayOutputStream();
    System.setOut(new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8));
    System.setErr(new PrintStream(errors, true, StandardCharsets.UTF_8));
  }

  @AfterEach
  void tearDown() {
    System.setOut(originalOut);
    System.setErr(originalErr);
  }

  @Nested
  @DisplayName("When using the score command")
  class Score {

    private Path write(String name, String content) throws IOException {
      Path path = directory.resolve(name);
      Files.createDirectories(path.getParent());
      Files.writeString(path, content);
      return path;
    }

    @Test
    @DisplayName("given alignments and a reference, when scoring, then a report is written")
    void givenAlignments_whenScoring_thenReportIsWritten() throws IOException {
      // Arrange
      Path reference = write("reference.fasta", ">a\nACD\n>b\nACD\n");
      Path topology = write("topology.3line", ">a\nACD\nMMO\n>b\nACD\nMMO\n");
      write("alignments/mafft_x.fasta", ">a\nACD\n>b\nACD\n");
      Path report = directory.resolve("report.csv");

      // Act
      int status =
          TranseptCli.execute(
              "score",
              "--reference", reference.toString(),
              "--topology", topology.toString(),
              "--msa-root", directory.resolve("alignments").toString(),
              "--glob", "*.fasta",
              "--output", report.toString());

      // Assert
      assertEquals(0, status);
      assertTrue(Files.readString(report).contains("mafft_x.fasta"));
    }

    @Test
    @DisplayName("given no alignment can be compared, when scoring, then the status is one")
    void givenOnlyWrongAlignments_whenScoring_thenStatusIsOne() throws IOException {
      // Arrange
      Path reference = write("reference.fasta", ">a\nACD\n>b\nACD\n");
      Path topology = write("topology.3line", ">a\nACD\nMMO\n>b\nACD\nMMO\n");
      write("alignments/MSA0.fasta", ">a\nACD\n>other\nACD\n");

      // Act
      int status =
          TranseptCli.execute(
              "score",
              "--reference", reference.toString(),
              "--topology", topology.toString(),
              "--msa-root", directory.resolve("alignments").toString(),
              "--output", directory.resolve("report.csv").toString());

      // Assert
      assertEquals(1, status);
    }

    @Test
    @DisplayName("given a missing reference, when scoring, then a usage error is reported")
    void givenMissingReference_whenScoring_thenUsageErrorIsReported() throws IOException {
      // Arrange
      Path topology = write("topology.3line", ">a\nACD\nMMO\n");

      // Act
      int status =
          TranseptCli.execute(
              "score",
              "--reference", directory.resolve("gone.fasta").toString(),
              "--topology", topology.toString(),
              "--msa-root", directory.toString());

      // Assert
      assertEquals(2, status);
    }
  }

  @Nested
  @DisplayName("When using the repair command")
  class Repair {

    private Path write(String name, String content) throws IOException {
      Path path = directory.resolve(name);
      Files.createDirectories(path.getParent());
      Files.writeString(path, content);
      return path;
    }

    @Test
    @DisplayName("given a gap inside a helix, when repairing, then it moves to the nearest end")
    void givenGapInsideHelix_whenRepairing_thenItMovesToTheNearestEnd() throws IOException {
      // Arrange: the gap of a splits its helix after two residues; the N-terminal end is nearer
      Path topology = write("topology.3line", ">a\nACDEF\nMMMMM\n>b\nACDEF\nMMMMM\n");
      Path alignment = write("in/mafft_x.fasta", ">a\nAC-DEF\n>b\nACDEF-\n");
      Path output = directory.resolve("out");

      // Act
      int status =
          TranseptCli.execute(
              "repair",
              "--topology", topology.toString(),
              "--output-dir", output.toString(),
              alignment.toString());

      // Assert
      assertEquals(0, status);
      List<String> lines = Files.readAllLines(output.resolve("mafft_x.fasta"));
      assertEquals(List.of(">a", "-ACDEF", ">b", "ACDEF-"), lines);
    }

    @Test
    @DisplayName("given several alignments, when repairing, then each one is written")
    void givenSeveralAlignments_whenRepairing_thenEachOneIsWritten() throws IOException {
      // Arrange
      Path topology = write("topology.3line", ">a\nACDEF\nMMMMM\n>b\nACDEF\nOOOOO\n");
      Path first = write("in/one.fasta", ">a\nACDEF-\n>b\nAC-DEF\n");
      Path second = write("in/two.fasta", ">a\nACD-EF\n>b\nACDEF-\n");
      Path output = directory.resolve("out");

      // Act
      int status =
          TranseptCli.execute(
              "repair",
              "--topology", topology.toString(),
              "--output-dir", output.toString(),
              first.toString(),
              second.toString());

      // Assert: outside the helices (b is all O) a gap stays where it was
      assertEquals(0, status);
      assertEquals(
          List.of(">a", "ACDEF-", ">b", "AC-DEF"), Files.readAllLines(output.resolve("one.fasta")));
      assertEquals(
          List.of(">a", "ACDEF-", ">b", "ACDEF-"), Files.readAllLines(output.resolve("two.fasta")));
    }

    @Test
    @DisplayName("given an alignment of other proteins, when repairing, then it fails")
    void givenAlignmentOfOtherProteins_whenRepairing_thenItFails() throws IOException {
      // Arrange
      Path topology = write("topology.3line", ">a\nACDEF\nMMMMM\n>b\nACDEF\nMMMMM\n");
      Path alignment = write("in/x.fasta", ">a\nACDEG\n>b\nACDEF\n");

      // Act
      int status =
          TranseptCli.execute(
              "repair",
              "--topology", topology.toString(),
              "--output-dir", directory.resolve("out").toString(),
              alignment.toString());

      // Assert: one line for the user, without stack trace
      assertNotEquals(0, status);
      assertFalse(Files.exists(directory.resolve("out/x.fasta")));
      String reported = errors.toString(StandardCharsets.UTF_8);
      assertTrue(reported.startsWith("Error: Invalid alignment in "), reported);
      assertFalse(reported.contains("\tat "), reported);
    }

    @Test
    @DisplayName("given the input directory as output, when repairing, then it refuses")
    void givenInputDirectoryAsOutput_whenRepairing_thenItRefuses() throws IOException {
      // Arrange
      Path topology = write("topology.3line", ">a\nACDEF\nMMMMM\n>b\nACDEF\nMMMMM\n");
      Path alignment = write("in/x.fasta", ">a\nACDEF\n>b\nACDEF\n");

      // Act
      int status =
          TranseptCli.execute(
              "repair",
              "--topology", topology.toString(),
              "--output-dir", directory.resolve("in").toString(),
              alignment.toString());

      // Assert
      assertEquals(2, status);
      assertEquals(">a\nACDEF\n>b\nACDEF\n", Files.readString(alignment));
    }

    @Test
    @DisplayName("given no alignment, when repairing, then a usage error is reported")
    void givenNoAlignment_whenRepairing_thenUsageErrorIsReported() throws IOException {
      // Arrange
      Path topology = write("topology.3line", ">a\nACDEF\nMMMMM\n");

      // Act
      int status =
          TranseptCli.execute(
              "repair", "--topology", topology.toString(), "--output-dir", directory.toString());

      // Assert
      assertEquals(2, status);
    }
  }

  @Nested
  @DisplayName("When using the run command")
  class Run {

    @Test
    @DisplayName("given a small budget, when running, then results are written and status is 0")
    void givenSmallBudget_whenRunning_thenResultsAreWritten() throws IOException {
      // Act
      int status = TranseptCli.execute(runArguments("run1", "left,right,true"));

      // Assert
      Path runDirectory = outputRoot.resolve("ejecuciones/synthetic/run1");
      assertEquals(0, status);
      assertTrue(Files.isRegularFile(runDirectory.resolve("FUN.csv")));
      String metadata = Files.readString(runDirectory.resolve("metadata.json"));
      assertTrue(metadata.contains("\"datasetRevision\""), metadata);
      assertTrue(metadata.contains("\"format\":\"transept-dataset-v1\""), metadata);
      assertTrue(metadata.contains("\"reference\":\"-\""), metadata);
    }

    @Test
    @DisplayName("given an existing run directory, when running, then status is 2")
    void givenExistingRunDirectory_whenRunning_thenStatusIsTwo() throws IOException {
      // Arrange
      Files.createDirectories(outputRoot.resolve("ejecuciones/synthetic/run2"));

      // Act & Assert
      assertEquals(2, TranseptCli.execute(runArguments("run2", "left,right")));
    }

    @Test
    @DisplayName("given only invalid FASTA files, when running, then fail without BioJava")
    void givenInvalidFiles_whenRunning_thenErrorReportIsWritten() throws IOException {
      // Arrange
      Path folder = emptyPrecomputed();
      Files.writeString(folder.resolve("broken.fasta"), ">unknown\nAAA\n");

      // Act
      int status = TranseptCli.execute(runArguments("run3"));

      // Assert
      Path run = outputRoot.resolve("ejecuciones/synthetic/run3");
      assertEquals(1, status);
      assertTrue(Files.readString(run.resolve(RunCommand.ERROR_FILE)).contains("none is valid"));
      assertFalse(Files.exists(run.resolve("seeds")));
    }

    @Test
    @DisplayName("given legacy methods, when running, then they cannot restrict the dataset")
    void givenLegacyMethods_whenRunning_thenAllDatasetFilesAreUsed() throws IOException {
      // Act
      int status = TranseptCli.execute(runArguments("legacy", "internal,left,unknown"));

      // Assert
      assertEquals(0, status);
      assertDatasetSeeds(outputRoot.resolve("ejecuciones/synthetic/legacy"));
    }

    private void assertDatasetSeeds(Path run) throws IOException {
      String metadata = Files.readString(run.resolve("metadata.json"));
      for (String method : SyntheticDataset.SEED_METHODS) {
        assertTrue(metadata.contains("\"method\":\"" + method + "\""), metadata);
      }
      assertFalse(metadata.contains("\"method\":\"internal:"), metadata);
      assertFalse(Files.exists(run.resolve("seeds")));
    }

    private Path emptyPrecomputed() throws IOException {
      Path folder = dataRoot.resolve("precomputed/synthetic");
      Files.move(folder, directory.resolve("original"));
      return Files.createDirectory(folder);
    }

    @Test
    @DisplayName("given missing options, when running, then picocli reports a usage error")
    void givenMissingOptions_whenRunning_thenUsageErrorIsReported() {
      // Act & Assert
      assertEquals(2, TranseptCli.execute("run", "--dataset", "x"));
      assertEquals(0, TranseptCli.execute("--version"));
    }

    @Test
    @DisplayName("given a stop requested during the run, when running, then it keeps its results")
    void givenStopRequestedDuringTheRun_whenRunning_thenItKeepsItsResults() throws Exception {
      // Arrange: a budget too large to finish, and a stop requested once the run has started
      Path runDirectory = outputRoot.resolve("ejecuciones/synthetic/stopped");
      Thread user =
          new Thread(
              () -> {
                try {
                  while (!Files.isRegularFile(runDirectory.resolve("progress.jsonl"))) {
                    Thread.sleep(20);
                  }
                  Files.writeString(runDirectory.resolve(StopRequest.FILE_NAME), "");
                } catch (IOException | InterruptedException exception) {
                  Thread.currentThread().interrupt();
                }
              });
      user.start();

      // Act
      int status =
          assertTimeoutPreemptively(
              Duration.ofSeconds(60),
              () ->
                  TranseptCli.execute(
                      "run",
                      "--data-root", dataRoot.toString(),
                      "--dataset", SyntheticDataset.NAME,
                      "--seeds", "left,right",
                      "--output-root", outputRoot.toString(),
                      "--run-id", "stopped",
                      "--seed", "3",
                      "--max-evaluations", "100000000",
                      "--population-size", "20",
                      "--progress-interval", "8"));
      user.join();

      // Assert
      String metadata = Files.readString(runDirectory.resolve("metadata.json"));
      assertEquals(0, status);
      assertTrue(metadata.contains("\"stoppedByUser\":true"), metadata);
      assertTrue(Files.isRegularFile(runDirectory.resolve("FUN.csv")));
      assertFalse(Files.exists(runDirectory.resolve(StopRequest.FILE_NAME)));
    }

    @Test
    @DisplayName("given no method option, when running, then all dataset seeds are recorded")
    void givenNoMethodOption_whenRunning_thenAllDatasetSeedsAreRecorded() throws IOException {
      // Act
      int status = TranseptCli.execute(withOptions(runArguments("auto"), "--repair-seeds"));

      // Assert
      assertEquals(0, status);
      Path run = outputRoot.resolve("ejecuciones/synthetic/auto");
      assertDatasetSeeds(run);
      String metadata = Files.readString(run.resolve("metadata.json"));
      assertTrue(metadata.contains("\"repairedGapRuns\":1"), metadata);
      String config = Files.readString(run.resolve("config.json"));
      assertTrue(config.contains("\"repairSeeds\":true"), config);
      assertTrue(config.contains("\"seedMethods\":[\"auto\"]"), config);
    }

    @ParameterizedTest(name = "{0}: repaired = {1}")
    @CsvSource({"default, true", "--repair-seeds, true", "--no-repair-seeds, false"})
    @DisplayName("given a repair option, when running, then the precomputed seeds follow it")
    void givenRepairOption_whenRunning_thenThePrecomputedSeedsFollowIt(
        String option, boolean repaired) throws IOException {
      // Arrange: the alignment "true" has one gap inside a helix
      List<String> arguments =
          new ArrayList<>(
              List.of(
                  "run",
                  "--data-root", dataRoot.toString(),
                  "--dataset", SyntheticDataset.NAME,
                  "--seeds", "true,left",
                  "--output-root", outputRoot.toString(),
                  "--run-id", "repair",
                  "--seed", "3",
                  "--max-evaluations", "50",
                  "--population-size", "20"));
      if (option.startsWith("--")) {
        arguments.add(option);
      }

      // Act
      int status = TranseptCli.execute(arguments.toArray(new String[0]));

      // Assert
      Path run = outputRoot.resolve("ejecuciones/synthetic/repair");
      String config = Files.readString(run.resolve("config.json"));
      String metadata = Files.readString(run.resolve("metadata.json"));
      assertEquals(0, status);
      assertTrue(config.contains("\"repairSeeds\":" + repaired), config);
      assertEquals(repaired, metadata.contains("\"repairedGapRuns\":1"), metadata);
    }

    @Test
    @DisplayName("given seeds computed in advance, when running, then the run reads them")
    void givenSeedsComputedInAdvance_whenRunning_thenTheRunReadsThem() throws IOException {
      // Arrange
      int prepared =
          TranseptCli.execute(
              "seeds",
              "--data-root", dataRoot.toString(),
              "--datasets", SyntheticDataset.NAME,
              "--output-root", outputRoot.toString(),
              "--count", "3");

      assertEquals(0, prepared);

      // Act: the cache is used only when the dataset has no FASTA files.
      assertEquals(0, TranseptCli.execute(runArguments("priority")));
      assertDatasetSeeds(outputRoot.resolve("ejecuciones/synthetic/priority"));
      emptyPrecomputed();
      int status = TranseptCli.execute(runArguments("precomputed"));

      // Assert
      assertEquals(0, status);
      assertTrue(
          Files.isRegularFile(outputRoot.resolve("internal_seeds/synthetic/manifest.tsv")));
      Path run = outputRoot.resolve("ejecuciones/synthetic/precomputed");
      String metadata = Files.readString(run.resolve("metadata.json"));
      assertTrue(metadata.contains("\"origin\":\"precomputed\""), metadata);
      assertTrue(!metadata.contains("\"origin\":\"computed\""), metadata);
      assertEquals(
          1, TranseptCli.execute(
              "seeds", "--data-root", dataRoot.toString(), "--datasets", "missing",
              "--output-root", outputRoot.toString()));
    }

    @Test
    @DisplayName("given a time limit, when running, then it stops by time and records it")
    void givenTimeLimit_whenRunning_thenItStopsByTimeAndRecordsIt() throws IOException {
      // Act
      int status =
          TranseptCli.execute(
              "run",
              "--data-root", dataRoot.toString(),
              "--dataset", SyntheticDataset.NAME,
              "--seeds", "left,right",
              "--output-root", outputRoot.toString(),
              "--run-id", "timed",
              "--seed", "3",
              "--max-time", "0.5",
              "--population-size", "10");

      // Assert
      Path run = outputRoot.resolve("ejecuciones/synthetic/timed");
      String config = Files.readString(run.resolve("config.json"));
      assertEquals(0, status);
      assertTrue(config.contains("\"maxTimeSeconds\":0.5"), config);
      assertTrue(config.contains("\"maxEvaluations\":null"), config);
    }

    @Test
    @DisplayName("given both stopping conditions, when running, then it fails with status 1")
    void givenBothStoppingConditions_whenRunning_thenStatusIsOne() {
      // Arrange
      String[] arguments = runArguments("both", "left,right");
      String[] withTime = Arrays.copyOf(arguments, arguments.length + 2);
      withTime[arguments.length] = "--max-time";
      withTime[arguments.length + 1] = "5";

      // Act & Assert
      assertEquals(1, TranseptCli.execute(withTime));
    }

    @Test
    @DisplayName("given a non-positive time, when resolving the limit, then it fails")
    void givenNonPositiveTime_whenResolvingLimit_thenIllegalArgumentExceptionIsThrown() {
      // Arrange
      RunCommand command = new RunCommand();
      command.maxTime = 0.0;

      // Act & Assert
      assertThrows(IllegalArgumentException.class, command::maxRunTime);
      command.maxTime = null;
      assertNull(command.maxRunTime());
    }

    @Test
    @DisplayName("given a configuration, when running NSGA-II, then metadata records it")
    void givenConfiguration_whenRunningNsgaTwo_thenMetadataRecordsIt() throws IOException {
      // Arrange
      Path file = directory.resolve("configuration.txt");
      Files.writeString(file, "\n--selection random --mutationProbability 0.5\n");
      String[] arguments = runArguments("configured", "left,right");
      String[] withFile = Arrays.copyOf(arguments, arguments.length + 2);
      withFile[arguments.length] = "--configuration-file";
      withFile[arguments.length + 1] = file.toString();

      // Act
      int status = TranseptCli.execute(withFile);

      // Assert
      String metadata =
          Files.readString(outputRoot.resolve("ejecuciones/synthetic/configured/metadata.json"));
      assertEquals(0, status);
      assertTrue(metadata.contains("--selection random"), metadata);
      assertTrue(metadata.contains("--mutationProbability 0.5"), metadata);
    }

    @Test
    @DisplayName("given an option and a configuration setting the same parameter, then it fails")
    void givenOptionAndConfigurationSettingSameParameter_whenResolving_thenItFails() {
      // Arrange
      RunCommand command = new RunCommand();
      command.mutation = MutationType.MERGE_GAP_RUNS;
      command.configuration = "--mutation randomChoice";

      // Act & Assert
      assertThrows(IllegalArgumentException.class, command::configurationText);
      command.mutation = null;
      command.configurationFile = directory.resolve("x.txt");
      assertThrows(IllegalArgumentException.class, command::configurationText);
    }

    @Test
    @DisplayName("given the options of the operators twice, when resolving, then it fails")
    void givenOperatorOptionsAlsoInConfiguration_whenResolving_thenItFails() {
      // Arrange
      RunCommand shift = new RunCommand();
      shift.maxShift = 5;
      shift.configuration = "--maxShift 10";
      RunCommand cuts = new RunCommand();
      cuts.cutCandidates = 2;
      cuts.configuration = "--cutCandidates 4";

      // Act & Assert
      assertThrows(IllegalArgumentException.class, shift::configurationText);
      assertThrows(IllegalArgumentException.class, cuts::configurationText);
    }

    @Test
    @DisplayName("given the options of the operators, when running, then they are recorded")
    void givenOperatorOptions_whenRunning_thenTheyAreRecorded() throws IOException {
      // Arrange
      String[] arguments = runArguments("operators", "left,right,true");
      String[] withOptions = Arrays.copyOf(arguments, arguments.length + 4);
      withOptions[arguments.length] = "--max-shift";
      withOptions[arguments.length + 1] = "7";
      withOptions[arguments.length + 2] = "--cut-candidates";
      withOptions[arguments.length + 3] = "3";

      // Act
      int status = TranseptCli.execute(withOptions);

      // Assert
      assertEquals(0, status);
      Path run = outputRoot.resolve("ejecuciones/synthetic/operators");
      String config = Files.readString(run.resolve("config.json"));
      assertTrue(config.contains("\"maxShift\":7"), config);
      assertTrue(config.contains("\"cutCandidates\":3"), config);
      String metadata = Files.readString(run.resolve("metadata.json"));
      assertTrue(metadata.contains("--maxShift 7"), metadata);
      assertTrue(metadata.contains("--cutCandidates 3"), metadata);
    }

    private String[] withOptions(String[] arguments, String... options) {
      String[] all = Arrays.copyOf(arguments, arguments.length + options.length);
      System.arraycopy(options, 0, all, arguments.length, options.length);
      return all;
    }

    @Test
    @DisplayName("given a dataset id, when running, then config and metadata record it")
    void givenDatasetId_whenRunning_thenConfigAndMetadataRecordIt() throws IOException {
      // Arrange
      String id = "123e4567-e89b-12d3-a456-426614174000";

      // Act
      int status =
          TranseptCli.execute(
              withOptions(runArguments("with-id", "left,right"), "--dataset-id", id));

      // Assert
      Path run = outputRoot.resolve("ejecuciones/synthetic/with-id");
      assertEquals(0, status);
      assertTrue(Files.readString(run.resolve("config.json")).contains("\"datasetId\":\"" + id));
      assertTrue(Files.readString(run.resolve("metadata.json")).contains("\"datasetId\":\"" + id));
    }

    @Test
    @DisplayName("given no dataset id, when running, then no id is recorded")
    void givenNoDatasetId_whenRunning_thenNoIdIsRecorded() throws IOException {
      // Act
      int status = TranseptCli.execute(runArguments("no-id", "left,right"));

      // Assert
      Path run = outputRoot.resolve("ejecuciones/synthetic/no-id");
      assertEquals(0, status);
      assertFalse(Files.readString(run.resolve("config.json")).contains("datasetId"));
      assertFalse(Files.readString(run.resolve("metadata.json")).contains("datasetId"));
    }

    @Test
    @DisplayName("given a dataset id that is not a UUID, when running, then a usage error is shown")
    void givenInvalidDatasetId_whenRunning_thenUsageErrorIsReported() {
      // Act & Assert
      assertEquals(
          2,
          TranseptCli.execute(
              withOptions(runArguments("bad-id", "left,right"), "--dataset-id", "not-a-uuid")));
    }

    @Test
    @DisplayName("given a missing seed directory, when running, then the seeds are computed")
    void givenMissingSeedDirectory_whenRunning_thenSeedsAreComputed() throws IOException {
      // Arrange
      Path missing = directory.resolve("absent");
      Files.delete(emptyPrecomputed());

      // Act
      int status = TranseptCli.execute(withOptions(runArguments("fallback"),
          "--internal-seeds-directory", missing.toString()));

      // Assert
      assertEquals(0, status);
      Path run = outputRoot.resolve("ejecuciones/synthetic/fallback");
      String metadata = Files.readString(run.resolve("metadata.json"));
      assertTrue(metadata.contains("\"origin\":\"computed\""), metadata);
      assertTrue(metadata.contains("\"method\":\"internal:biojava-g20x2\""), metadata);
      assertTrue(Files.isRegularFile(run.resolve("seeds/biojava-g20x2.fasta")));
      assertFalse(Files.exists(missing));
    }

    @Test
    @DisplayName("given a prepared seed directory, when running elsewhere, then the run uses it")
    void givenPreparedSeedDirectory_whenRunningElsewhere_thenTheRunUsesIt() throws IOException {
      // Arrange: seeds prepared in another output root
      emptyPrecomputed();
      Path prepared = directory.resolve("prepared");
      int preparedStatus =
          TranseptCli.execute(
              "seeds",
              "--data-root", dataRoot.toString(),
              "--datasets", SyntheticDataset.NAME,
              "--output-root", prepared.toString(),
              "--count", "3");

      // Act
      int without = TranseptCli.execute(runArguments("computed"));
      int with =
          TranseptCli.execute(
              withOptions(
                  runArguments("reused"),
                  "--internal-seeds-directory",
                  prepared.resolve("internal_seeds/synthetic").toString()));

      // Assert
      assertEquals(0, preparedStatus);
      assertEquals(0, without);
      assertEquals(0, with);
      String computed =
          Files.readString(outputRoot.resolve("ejecuciones/synthetic/computed/metadata.json"));
      String reused =
          Files.readString(outputRoot.resolve("ejecuciones/synthetic/reused/metadata.json"));
      assertTrue(computed.contains("\"origin\":\"computed\""), computed);
      assertTrue(reused.contains("\"origin\":\"precomputed\""), reused);
      assertFalse(reused.contains("\"origin\":\"computed\""), reused);
    }

    @Test
    @DisplayName("given a run, when reading its metadata, then the structures report the coverage")
    void givenRun_whenReadingItsMetadata_thenTheStructuresReportTheCoverage() throws IOException {
      // Act
      int status = TranseptCli.execute(runArguments("coverage", "left,right"));

      // Assert
      String metadata =
          Files.readString(outputRoot.resolve("ejecuciones/synthetic/coverage/metadata.json"));
      assertEquals(0, status);
      assertTrue(metadata.contains("\"coverage\":1.0"), metadata);
      assertFalse(metadata.contains("\"structuralCoverage\""), metadata);
      assertTrue(metadata.contains("\"tmStructuralCoverage\":1.0"), metadata);
    }

    private String[] runArguments(String runId, String seeds) {
      return withOptions(runArguments(runId), "--seeds", seeds);
    }

    private String[] runArguments(String runId) {
      return new String[] {
        "run",
        "--data-root", dataRoot.toString(),
        "--dataset", SyntheticDataset.NAME,
        "--output-root", outputRoot.toString(),
        "--run-id", runId,
        "--seed", "7",
        "--max-evaluations", "60",
        "--population-size", "10",
        "--progress-interval", "20"
      };
    }
  }

  @Nested
  @DisplayName("When using the algorithms command")
  class Algorithms {

    @Test
    @DisplayName("given the command, when run, then it lists every algorithm with its objectives")
    void givenCommand_whenRun_thenItListsEveryAlgorithmWithItsObjectives() {
      // Arrange
      PrintStream original = System.out;
      ByteArrayOutputStream output = new ByteArrayOutputStream();
      System.setOut(new PrintStream(output, true, StandardCharsets.UTF_8));

      // Act
      int status;
      try {
        status = TranseptCli.execute("algorithms");
      } finally {
        System.setOut(original);
      }

      // Assert
      String json = output.toString(StandardCharsets.UTF_8);
      assertEquals(0, status);
      for (AlgorithmType type : AlgorithmType.values()) {
        assertTrue(json.contains("\"name\":\"" + type + "\""), type.toString());
      }
      assertTrue(
          json.contains(
              "\"name\":\"GENETIC_ALGORITHM\",\"minObjectives\":1,\"maxObjectives\":1"),
          json);
      assertTrue(json.contains("\"parameterSpace\":\"MSASPEA2.yaml\""), json);
    }
  }

  @Nested
  @DisplayName("When using the baseline command")
  class Baseline {

    @Test
    @DisplayName("given a dataset, when scoring, then a CSV file is written")
    void givenDataset_whenScoring_thenCsvFileIsWritten() throws IOException {
      // Arrange
      Path csv = directory.resolve("baselines.csv");

      // Act
      int status =
          TranseptCli.execute(
              "baseline",
              "--data-root", dataRoot.toString(),
              "--datasets", SyntheticDataset.NAME,
              "--output", csv.toString());

      // Assert
      List<String> lines = Files.readAllLines(csv);
      assertEquals(0, status);
      assertEquals("dataset,method,SOPwTP,lDDT,file,status,message", lines.get(0));
      assertEquals(4, lines.size());
    }

    @Test
    @DisplayName("given alignment files, when scoring, then only they are written")
    void givenAlignmentFiles_whenScoring_thenOnlyTheyAreWritten() throws IOException {
      // Arrange
      Path csv = directory.resolve("seeds.csv");

      // Act
      int status =
          TranseptCli.execute(
              "baseline",
              "--data-root", dataRoot.toString(),
              "--datasets", SyntheticDataset.NAME,
              "--alignments", leftSeed().toString(),
              "--output", csv.toString());

      // Assert
      List<String> lines = Files.readAllLines(csv);
      assertEquals(0, status);
      assertEquals(2, lines.size());
      assertTrue(lines.get(1).contains("\"left\""), lines.get(1));
    }

    @Test
    @DisplayName("given alignment files and two datasets, when scoring, then it fails")
    void givenAlignmentFilesAndTwoDatasets_whenScoring_thenItFails() {
      // Act
      int status =
          TranseptCli.execute(
              "baseline",
              "--data-root", dataRoot.toString(),
              "--datasets", SyntheticDataset.NAME + ",other",
              "--alignments", leftSeed().toString());

      // Assert
      assertNotEquals(0, status);
    }

    private Path leftSeed() {
      return dataRoot
          .resolve("precomputed")
          .resolve(SyntheticDataset.NAME)
          .resolve("left_" + SyntheticDataset.NAME + ".fasta");
    }

    @Test
    @DisplayName("given a failed score, when formatting, then status and message are reported")
    void givenFailedScore_whenFormatting_thenStatusAndMessageAreReported() {
      // Arrange
      BaselineScore failed = new BaselineScore("d", "m", "f.fasta", List.of(), "bad \"file\"");

      // Act
      String csv = BaselineCommand.toCsv(List.of(failed));

      // Assert
      assertEquals("\"d\",\"m\",,,\"f.fasta\",failed,\"bad \"\"file\"\"\"", csv.split("\n")[1]);
    }
  }

  @Nested
  @DisplayName("When choosing the algorithm")
  class Algorithm {

    @Test
    @DisplayName("given PAES, when running, then the metadata records it and pm defaults to 1")
    void givenPaes_whenRunning_thenMetadataRecordsItAndMutationIsOne() throws IOException {
      // Act
      int status =
          TranseptCli.execute(
              "run",
              "--data-root", dataRoot.toString(),
              "--dataset", SyntheticDataset.NAME,
              "--seeds", "left,right",
              "--output-root", outputRoot.toString(),
              "--run-id", "paes",
              "--seed", "3",
              "--max-evaluations", "50",
              "--population-size", "20",
              "--algorithm", "PAES");

      // Assert
      Path runDirectory = outputRoot.resolve("ejecuciones/synthetic/paes");
      assertEquals(0, status);
      assertTrue(Files.readString(runDirectory.resolve("metadata.json"))
          .contains("\"algorithmType\":\"PAES\""));
      assertTrue(Files.readString(runDirectory.resolve("config.json"))
          .contains("\"mutationProbability\":1.0"));
    }

    @Test
    @DisplayName("given new operators, when running, then the configuration records them")
    void givenNewOperators_whenRunning_thenConfigurationRecordsThem() throws IOException {
      // Act
      int status =
          TranseptCli.execute(
              "run",
              "--data-root", dataRoot.toString(),
              "--dataset", SyntheticDataset.NAME,
              "--seeds", "left,right",
              "--output-root", outputRoot.toString(),
              "--run-id", "operators",
              "--seed", "3",
              "--max-evaluations", "50",
              "--population-size", "20",
              "--mutation", "RANDOM_CHOICE");

      // Assert
      String config =
          Files.readString(outputRoot.resolve("ejecuciones/synthetic/operators/config.json"));
      assertEquals(0, status);
      assertTrue(config.contains("\"mutationType\":\"RANDOM_CHOICE\""), config);
    }

    @ParameterizedTest
    @CsvSource({"PAES, , 1.0", "NSGA_II, , 0.2", "SMS_EMOA, , 0.2", "PAES, 0.5, 0.5"})
    @DisplayName("given an algorithm, when resolving pm, then the explicit or default is used")
    void givenAlgorithm_whenResolvingMutationProbability_thenExplicitOrDefaultValueIsUsed(
        AlgorithmType algorithm, Double explicit, double expected) {
      // Arrange
      RunCommand command = new RunCommand();
      command.algorithm = algorithm;
      command.mutationProbability = explicit;

      // Act & Assert
      assertEquals(expected, command.effectiveMutationProbability());
    }

    @Test
    @DisplayName("given an unknown algorithm, when running, then picocli reports a usage error")
    void givenUnknownAlgorithm_whenRunning_thenUsageErrorIsReported() {
      // Act & Assert
      assertEquals(2, TranseptCli.execute("run", "--algorithm", "SPEA2"));
    }
  }
}
