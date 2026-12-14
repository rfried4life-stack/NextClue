// Run LIRICAL (phenotype-only) on many patients with one data load.
// Same analysis as `lirical phenopacket` without --vcf; loading once saves ~30 s per patient.
//
//   java -cp <lirical jars> Batch.java <lirical data dir> <jobs.tsv> <out.tsv> [threads]
//
// jobs.tsv: patient \t age_years (blank = unknown) \t sex (FEMALE/MALE/other) \t present HPO ids (comma) \t excluded (comma)
// out.tsv : patient \t rank \t disease \t log10_lr \t posttest   (every disease, best first)
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;

import org.monarchinitiative.lirical.configuration.LiricalBuilder;
import org.monarchinitiative.lirical.core.Lirical;
import org.monarchinitiative.lirical.core.analysis.*;
import org.monarchinitiative.lirical.core.analysis.probability.PretestDiseaseProbabilities;
import org.monarchinitiative.lirical.core.model.*;
import org.monarchinitiative.phenol.annotations.io.hpo.DiseaseDatabase;
import org.monarchinitiative.phenol.ontology.data.TermId;

public class Batch {
    static List<TermId> terms(String s) {
        return s.isBlank() ? List.of() : Arrays.stream(s.split(",")).map(String::trim).filter(t -> !t.isEmpty())
                .map(TermId::of).collect(Collectors.toList());
    }

    public static void main(String[] a) throws Exception {
        int threads = a.length > 3 ? Integer.parseInt(a[3]) : 4;
        Lirical lirical = LiricalBuilder.builder(Path.of(a[0])).parallelism(threads).build();
        Set<DiseaseDatabase> dbs = Set.of(DiseaseDatabase.OMIM, DiseaseDatabase.DECIPHER);   // CLI default (no --use-orphanet)
        List<TermId> ids = lirical.phenotypeService().diseases().hpoDiseases()
                .map(d -> d.id()).filter(id -> dbs.stream().anyMatch(db -> id.getPrefix().equals(db.prefix())))
                .collect(Collectors.toList());
        AnalysisOptions opts = AnalysisOptions.builder()
                .genomeBuild(GenomeBuild.HG38).transcriptDatabase(TranscriptDatabase.REFSEQ)
                .setDiseaseDatabases(dbs).useGlobal(false).useStrictPenalties(false)
                .pretestProbability(PretestDiseaseProbabilities.uniform(ids)).build();
        List<String> jobs = Files.readAllLines(Path.of(a[1]));
        long t0 = System.currentTimeMillis();
        try (PrintWriter out = new PrintWriter(Files.newBufferedWriter(Path.of(a[2])))) {
            out.println("patient\trank\tdisease\tlog10_lr\tposttest");
            int n = 0;
            for (String line : jobs) {
                if (line.isBlank() || line.startsWith("patient\t")) continue;
                String[] f = line.split("\t", -1);
                Age age = f[1].isBlank() ? null : Age.of((int) Double.parseDouble(f[1]),
                        (int) Math.round((Double.parseDouble(f[1]) % 1) * 12) % 12, 0);
                Sex sex = f[2].equals("FEMALE") ? Sex.FEMALE : f[2].equals("MALE") ? Sex.MALE : Sex.UNKNOWN;
                AnalysisData data = AnalysisData.of(f[0], age, sex, terms(f[3]), terms(f[4]), GenesAndGenotypes.empty());
                AnalysisResults res = lirical.analysisRunner().run(data, opts);
                int r = 0;
                for (TestResult t : (Iterable<TestResult>) res.resultsWithDescendingPostTestProbability()::iterator) {
                    out.printf(Locale.ROOT, "%s\t%d\t%s\t%.6f\t%.6g%n", f[0], ++r, t.diseaseId().getValue(),
                            Math.log10(t.getCompositeLR()), t.posttestProbability());
                }
                if (++n % 25 == 0) System.err.printf("%d patients, %.0f s%n", n, (System.currentTimeMillis() - t0) / 1000.0);
            }
        }
        lirical.analysisRunner().close();
    }
}
