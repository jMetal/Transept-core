package org.transept.structure;

import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;
import org.junit.jupiter.api.Test;
import org.transept.alignment.Msa;
import org.transept.model.ProteinSequence;
import org.transept.model.ProteinSet;

class StructuralReadinessTest {

  @Test
  void givenTwoStructures_whenSeedsShareContacts_thenTheyAreComparable() {
    ProteinSet proteins = new ProteinSet(List.of(
        ProteinSequence.withoutTopology("a", "AC"),
        ProteinSequence.withoutTopology("b", "AC")));
    ProteinStructures structures = new ProteinStructures(
        List.of(mapping("a"), mapping("b")),
        List.of(new float[][] {{0, 3}, {3, 0}}, new float[][] {{0, 4}, {4, 0}}));
    assertTrue(structures.hasComparableContact(Msa.fromAlignedRows(proteins,
        List.of("AC", "AC")), 15.0f));
    assertFalse(structures.hasComparableContact(Msa.fromAlignedRows(proteins,
        List.of("AC-", "-AC")), 15.0f));
    assertFalse(structures.hasComparableContact(Msa.fromAlignedRows(proteins,
        List.of("AC", "AC")), 2.0f));
  }

  private static StructureMapping mapping(String id) {
    return new StructureMapping(id, MappingStatus.NUMBERED, 1.0, 1.0, new int[] {0, 1}, "");
  }
}
