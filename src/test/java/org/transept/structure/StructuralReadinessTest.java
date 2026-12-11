package org.transept.structure;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.transept.alignment.Msa;
import org.transept.model.ProteinSequence;
import org.transept.model.ProteinSet;

@DisplayName("Unit tests for the structural readiness checks of ProteinStructures")
class StructuralReadinessTest {

  private static final float CUTOFF = 15.0f;

  private ProteinSet proteins;
  private ProteinStructures structures;

  @BeforeEach
  void setUp() {
    proteins =
        new ProteinSet(
            List.of(
                ProteinSequence.withoutTopology("a", "AC"),
                ProteinSequence.withoutTopology("b", "AC")));
    structures =
        new ProteinStructures(
            List.of(mapping("a", MappingStatus.NUMBERED), mapping("b", MappingStatus.NUMBERED)),
            List.of(new float[][] {{0, 3}, {3, 0}}, new float[][] {{0, 4}, {4, 0}}));
  }

  private Msa alignment(String first, String second) {
    return Msa.fromAlignedRows(proteins, List.of(first, second));
  }

  @Test
  @DisplayName("given residues aligned and close in both proteins, when checking, then comparable")
  void givenResiduesAlignedAndClose_whenChecking_thenComparable() {
    // Act & Assert
    assertTrue(structures.hasComparableContact(alignment("AC", "AC"), CUTOFF));
  }

  @Test
  @DisplayName("given residues that never share a column, when checking, then not comparable")
  void givenResiduesNeverSharingColumn_whenChecking_thenNotComparable() {
    // Act & Assert
    assertFalse(structures.hasComparableContact(alignment("AC-", "-AC"), CUTOFF));
  }

  @Test
  @DisplayName("given a cutoff below every distance, when checking, then not comparable")
  void givenCutoffBelowEveryDistance_whenChecking_thenNotComparable() {
    // Act & Assert
    assertFalse(structures.hasComparableContact(alignment("AC", "AC"), 2.0f));
  }

  @Test
  @DisplayName("given a protein without a usable structure, when checking, then it is ignored")
  void givenProteinWithoutUsableStructure_whenChecking_thenItIsIgnored() {
    // Arrange
    ProteinStructures single =
        new ProteinStructures(
            List.of(
                mapping("a", MappingStatus.NUMBERED), mapping("b", MappingStatus.MISSING_FILES)),
            List.of(new float[][] {{0, 3}, {3, 0}}, new float[][] {{0, 4}, {4, 0}}));

    // Act & Assert
    assertEquals(1, single.usableCount());
    assertFalse(single.hasComparableContact(alignment("AC", "AC"), CUTOFF));
  }

  @Test
  @DisplayName("given both structures usable, when counting, then two are usable")
  void givenBothStructuresUsable_whenCounting_thenTwoAreUsable() {
    // Act & Assert
    assertEquals(2, structures.usableCount());
  }

  @Test
  @DisplayName("given a negative residue index, when asking for its structure row, then -1")
  void givenNegativeResidueIndex_whenAskingForItsStructureRow_thenMinusOne() {
    // Act & Assert
    assertEquals(-1, structures.structureIndex(0, -1));
    assertEquals(-1, structures.structureIndex(0, 2));
    assertEquals(1, structures.structureIndex(0, 1));
  }

  private static StructureMapping mapping(String id, MappingStatus status) {
    return new StructureMapping(id, status, 1.0, 1.0, new int[] {0, 1}, "");
  }
}
