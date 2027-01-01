package org.mitre.synthea.export;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import com.google.gson.JsonParser;

import java.io.PrintWriter;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

import org.junit.Test;
import org.mitre.synthea.engine.Module;
import org.mitre.synthea.engine.State;
import org.mitre.synthea.world.agents.PayerManager;
import org.mitre.synthea.world.agents.Person;
import org.mitre.synthea.world.concepts.HealthRecord.Code;
import org.mitre.synthea.world.concepts.HealthRecord.EncounterType;
import org.mitre.synthea.world.concepts.HealthRecord.Observation;

/** Exercise real transitions without simulating unrelated clinical histories. */
public class BreastGeneSelectionTest {
  private static final long BASE = 1609459200000L;
  private static final long MONTH = 2592000000L;

  private Module module(String name) throws Exception {
    String path = "src/main/resources/modules/breast_cancer/tumor_" + name + ".json";
    return new Module(JsonParser.parseString(Files.readString(Paths.get(path)))
        .getAsJsonObject(), true);
  }

  private PrintWriter output(String folder, String filename) throws Exception {
    return folder == null ? new PrintWriter(Writer.nullWriter())
        : new PrintWriter(Files.newBufferedWriter(Paths.get(folder, filename)));
  }

  // Derive expectations from the executed draw state, independently of its saved value.
  private Map<String, String> trace(Module module, Person person, String name, long time) {
    Map<String, String> selected = new HashMap<>();
    String draw = null;
    for (int step = 0; !"Terminal".equals(name); step++) {
      assertTrue("Loop at " + name, step < 3000);
      if (name.equals("Select_Driver_Gene")) {
        draw = "general";
      } else if (name.matches("(Chemo|Endocrine|HER2|CDK46)(_Resistance)?_Draw(_[12])?")) {
        draw = name.split("_")[0].toLowerCase(java.util.Locale.ROOT)
            + (name.contains("Resistance") ? ":resistance:" : ":sensitivity:")
            + (name.endsWith("_2") ? "2" : "1");
      }
      State state = module.getState(name).clone();
      assertTrue(name, state.run(person, time, false));
      if (name.startsWith("Record_") && !name.startsWith("Record_Trend_")) {
        String gene = name.split("_")[1];
        assertTrue(gene, draw != null && selected.put(gene, draw) == null);
      }
      name = state.transition(person, time);
    }
    return selected;
  }

  @Test
  public void treatmentCanBeUnknownWithoutLosingItsSource() throws Exception {
    PayerManager.loadNoInsurance();
    Person person = new Person(527L);
    person.attributes.put(Person.BIRTHDATE, BASE);
    person.coverage.setPlanToNoInsurance(BASE);
    person.record.encounterStart(BASE, EncounterType.AMBULATORY);
    person.attributes.put("has_gene_ERBB2", true);
    person.attributes.put("driver_selection_ERBB2", "her2:resistance:2");
    person.attributes.put("breast_cancer_survival", "no");
    person.attributes.put("breast_cancer_HER2", "HER2-positive");
    person.attributes.put("tumor_response_sequencing_phase", "final");
    person.attributes.put("HER2_medication", "given");
    Module response = module("response_sequencing");
    String entry = response.getState("Post_Treatment_Genome_Sequencing").transition(person, BASE);
    trace(response, person, entry, BASE + MONTH);
    assertEquals("increasing", person.attributes.get("clone_trend_ERBB2"));
    person.attributes.remove("HER2_medication");
    trace(response, person, entry, BASE + 2 * MONTH);
    assertEquals("unknown", person.attributes.get("clone_trend_ERBB2"));
    assertEquals("her2:resistance:2", person.attributes.get("driver_selection_ERBB2"));
  }

  @Test
  public void generalDrawsRespondToExposureAndResetAtTheNextVisit() throws Exception {
    PayerManager.loadNoInsurance();
    Person person = new Person(83161L);
    person.attributes.put(Person.BIRTHDATE, BASE);
    person.coverage.setPlanToNoInsurance(BASE);
    person.record.encounterStart(BASE, EncounterType.AMBULATORY);
    String[] genes = {"PIK3CA", "GATA3", "MAP3K1", "MAP2K4", "AKT1"};
    for (String gene : genes) {
      person.attributes.put("has_gene_" + gene, true);
      person.attributes.put("driver_selection_" + gene, "general");
    }
    // These genes have no treatment association, so their trend is never directional.
    String[] neutral = {"PBRM1", "SF3B1", "FOXA1", "TBX3", "ARHGAP35", "CBLB", "KDM5C", "PIK3R1",
        "SMAD4", "KMT2D"};
    for (String gene : neutral) {
      person.attributes.put("has_gene_" + gene, true);
      person.attributes.put("driver_selection_" + gene, "general");
    }
    person.attributes.put("breast_cancer_survival", "no");
    person.attributes.put("breast_cancer_HER2", "HER2-positive");
    person.attributes.put("tumor_response_sequencing_phase", "final");
    person.attributes.put("ER_medication", "given");
    Module response = module("response_sequencing");
    String entry = response.getState("Post_Treatment_Genome_Sequencing").transition(person, BASE);
    trace(response, person, entry, BASE + MONTH);
    // Endocrine sensitivity can coexist with a worsening overall trajectory.
    for (String gene : genes) {
      assertEquals("decreasing", person.attributes.get("clone_trend_" + gene));
    }
    for (String gene : neutral) {
      assertEquals(gene, "unknown", person.attributes.get("clone_trend_" + gene));
    }
    person.attributes.remove("ER_medication");
    person.attributes.put("HER2_medication", "given");
    trace(response, person, entry, BASE + 2 * MONTH);
    assertEquals("increasing", person.attributes.get("clone_trend_PIK3CA"));
    assertEquals("unknown", person.attributes.get("clone_trend_GATA3"));
    assertEquals("unknown", person.attributes.get("clone_trend_AKT1"));
    assertEquals("general", person.attributes.get("driver_selection_PIK3CA"));
  }

  @Test
  public void checkBothDrawsAndRepeatedVisits() throws Exception {
    checkProfiles(1729L, false, System.getProperty("breast.test.output"));
  }

  @Test
  public void checkIncompleteMedicationHistories() throws Exception {
    checkProfiles(81729L, true, System.getProperty("breast.test.incomplete"));
  }

  private void checkProfiles(long seed, boolean incomplete, String folder) throws Exception {
    PayerManager.loadNoInsurance();
    Module assignment = module("driver_assignment");
    Module response = module("response_sequencing");
    Set<String> routes = new HashSet<>();
    Set<String> generalTrends = new HashSet<>();
    try (PrintWriter obs = output(folder, "observations.csv");
        PrintWriter draws = output(folder, "breast_cancer_gene_selection.csv")) {
      obs.println("DATE,PATIENT,ENCOUNTER,CATEGORY,CODE,DESCRIPTION,VALUE,UNITS,TYPE");
      draws.println("patient_id,gene,gene_selection_source,treatment_group,association,"
          + "draw_number,baseline_date");
      for (int i = 0; i < 4096; i++) {
        int target = i % 16 + 1;
        boolean er = (i & 16) != 0;
        boolean pr = (i & 32) != 0;
        boolean her2 = (i & 64) != 0;
        boolean survives = (i & 128) != 0;
        int stage = (i >> 8) % 4;
        boolean chemo = stage >= 2 || !(er || pr || her2);
        String id = "profile" + i;
        Person p = new Person(seed + i);
        p.attributes.put(Person.BIRTHDATE, BASE);
        p.coverage.setPlanToNoInsurance(BASE);
        p.record.encounterStart(BASE, EncounterType.AMBULATORY);
        String[] codes = {"258215001", "258219001", "258224005", "258228008"};
        p.record.observation(BASE, "21908-9", new Code("SNOMED-CT", codes[stage],
            "Stage " + (stage + 1) + " (qualifier value)"));
        p.attributes.put("breast_cancer_survival", survives ? "yes" : "no");
        p.attributes.put("breast_cancer_triple_negative", !(er || pr || her2));
        for (String marker : new String[]{"ER", "PR", "HER2"}) {
          boolean positive = marker.equals("ER") ? er : marker.equals("PR") ? pr : her2;
          p.attributes.put("breast_cancer_" + marker,
              marker + (positive ? "-positive" : "-negative"));
        }
        Map<String, String> selected = trace(assignment, p, "Assign_" + target + "_Drivers", BASE);
        assertEquals(id, target, selected.size());
        for (Map.Entry<String, String> entry : selected.entrySet()) {
          String gene = entry.getKey();
          String draw = entry.getValue();
          routes.add(draw);
          assertEquals(id + gene, draw, p.attributes.get("driver_selection_" + gene));
          if ("ERBB2".equals(gene)) {
            assertTrue(her2 && draw.startsWith("her2:") && draw.endsWith(":2"));
          }
          if (("TP53".equals(gene) && draw.startsWith("chemo:"))
              || ("ESR1".equals(gene) && draw.startsWith("endocrine:"))) {
            assertEquals(survives ? "sensitive" : "resistant",
                p.attributes.get(gene.equals("TP53") ? "chemo_tp53_role" : "endocrine_esr1_role"));
          }
          String row = CSVExporter.breastGeneSelection(p, id, gene, BASE);
          String source = draw.equals("general") ? "general,,," : "treatment_related,"
              + draw.replace(':', ',');
          assertEquals(id + "," + gene + "," + source + "," + ExportHelper.iso8601Timestamp(BASE),
              row.trim());
          draws.print(row);
        }
        if (chemo && (!incomplete || i % 3 != 0)) {
          p.attributes.put("chemoMed", "given");
        }
        p.attributes.put("tumor_response_sequencing_phase", "post_chemo");
        String entry = response.getState("Post_Treatment_Genome_Sequencing").transition(p, BASE);
        trace(response, p, entry, BASE + MONTH);
        p.attributes.put("tumor_response_sequencing_phase", "final");
        if ((er || pr) && (!incomplete || i % 3 != 0)) {
          p.attributes.put("ER_medication", "given");
        }
        if (er && pr && (!incomplete || i % 5 == 0)) {
          p.attributes.put("ER_PR_medication", "given");
        }
        if (her2 && (!incomplete || i % 3 == 2)) {
          p.attributes.put("HER2_medication", "given");
        }
        trace(response, p, entry, BASE + 2 * MONTH);
        Set<String> observations = new HashSet<>();
        for (Observation o : p.record.encounters.get(0).observations) {
          if (!o.codes.isEmpty()) {
            if (o.name.startsWith("Record_Trend_")) {
              String gene = o.name.split("_")[2];
              assertTrue(selected.containsKey(gene));
              assertTrue(observations.add(gene + "/" + o.start));
              if ("general".equals(selected.get(gene))) {
                generalTrends.add(o.value.toString());
              }
            }
            obs.println(ExportHelper.iso8601Timestamp(o.start) + "," + id
                + ",,laboratory," + o.codes.get(0).code + "," + o.codes.get(0).display
                + "," + ExportHelper.getObservationValue(o) + ",,text");
          }
        }
        assertEquals(2 * target, observations.size());
      }
    }
    assertEquals(Set.of("increasing", "decreasing", "stable", "unknown"), generalTrends);
    for (String group : new String[]{"chemo", "endocrine", "her2", "cdk46"}) {
      assertTrue(routes.toString(), routes.contains(group + ":resistance:1"));
      assertTrue(routes.toString(), routes.contains(group + ":resistance:2"));
    }
  }
}
