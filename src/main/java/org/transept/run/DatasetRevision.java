package org.transept.run;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.TreeMap;
import org.transept.io.StructureDataReader;
import org.transept.model.ProteinSet;

/** Content revision of the common dataset inputs, independent of their absolute location. */
public record DatasetRevision(String sha256, Map<String, String> files) {
  private static final String FORMAT = "transept-dataset-v1";

  static DatasetRevision read(RunConfiguration configuration, ProteinSet proteins)
      throws IOException {
    Map<String, String> files = new TreeMap<>();
    add(files, "topology", configuration.topologyFile());
    add(files, "reference", referenceFile(configuration));
    for (var protein : proteins.proteins()) {
      String id = protein.id();
      add(files, "distances/" + id,
          StructureDataReader.distanceFile(configuration.distanceDirectory(), id));
      add(files, "indices/" + id,
          StructureDataReader.indexFile(configuration.distanceDirectory(), id));
      add(files, "pdb/" + id, configuration.pdbDirectory().resolve(id + ".pdb"));
    }
    return new DatasetRevision(digest(files), Map.copyOf(files));
  }

  private static Path referenceFile(RunConfiguration configuration) {
    String filename = configuration.dataset() + ".fasta";
    Path legacy = configuration.dataRoot().resolve("reference_alignments").resolve(filename);
    return Files.isRegularFile(legacy) ? legacy
        : configuration.dataRoot().resolve("GPCRdb_reference_alignments").resolve(filename);
  }

  private static void add(Map<String, String> files, String role, Path path) throws IOException {
    files.put(role, Files.isRegularFile(path) ? Experiment.sha256(path) : "-");
  }

  private static String digest(Map<String, String> files) {
    try {
      MessageDigest digest = MessageDigest.getInstance("SHA-256");
      digest.update((FORMAT + "\n").getBytes(StandardCharsets.UTF_8));
      files.forEach((role, hash) -> {
        String key = HexFormat.of().formatHex(role.getBytes(StandardCharsets.UTF_8));
        digest.update((key + "\t" + hash + "\n").getBytes(StandardCharsets.UTF_8));
      });
      return HexFormat.of().formatHex(digest.digest());
    } catch (NoSuchAlgorithmException exception) {
      throw new IllegalStateException("SHA-256 is not available", exception);
    }
  }

  Map<String, Object> toMap() {
    Map<String, Object> result = new LinkedHashMap<>();
    result.put("format", FORMAT);
    result.put("sha256", sha256);
    result.put("files", new TreeMap<>(files));
    return result;
  }
}
