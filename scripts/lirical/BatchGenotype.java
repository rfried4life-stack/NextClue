// Run LIRICAL WITH genotypes on many patients with one data load (Experiment 5, scripts/dna_h2h.py).
// Same analysis as `lirical phenopacket --vcf`, except the variants come pre-annotated from a table
// instead of LIRICAL's Exomiser variant database, so both tools see identical variant information.
// Pathogenicity per variant follows LIRICAL's Exomiser adapter (loss of function 1.0, missense =
// REVEL, in-frame 0.85, splice region 0.8, synonymous 0.1); frequency is in percent (0 = absent).
//
//   java -cp <lirical jars> BatchGenotype.java <lirical data dir> <jobs.tsv> <variants.tsv> <out.tsv> [threads]
//
// jobs.tsv    : patient \t age_years \t sex \t present HPO ids (comma) \t excluded (comma)
// variants.tsv: patient gene chrom pos ref alt alt_count freq_percent pathogenicity (with header)
// out.tsv     : patient \t rank \t disease \t log10_lr \t posttest   (every disease, best first)
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;

import org.monarchinitiative.lirical.configuration.LiricalBuilder;
import org.monarchinitiative.lirical.core.Lirical;
import org.monarchinitiative.lirical.core.analysis.*;
import org.monarchinitiative.lirical.core.analysis.probability.PretestDiseaseProbabilities;
import org.monarchinitiative.lirical.core.model.*;
import org.monarchinitiative.phenol.annotations.formats.GeneIdentifier;
import org.monarchinitiative.phenol.annotations.formats.GeneIdentifiers;
import org.monarchinitiative.phenol.annotations.io.hpo.DiseaseDatabase;
import org.monarchinitiative.phenol.ontology.data.TermId;
import org.monarchinitiative.svart.*;
import org.monarchinitiative.svart.assembly.GenomicAssemblies;
import org.monarchinitiative.svart.assembly.GenomicAssembly;

public class BatchGenotype {
    static List<TermId> terms(String s) {
        return s.isBlank() ? List.of() : Arrays.stream(s.split(",")).map(String::trim).filter(t -> !t.isEmpty())
                .map(TermId::of).collect(Collectors.toList());
    }

    public static void main(String[] a) throws Exception {
        int threads = a.length > 4 ? Integer.parseInt(a[4]) : 2;
        Lirical lirical = LiricalBuilder.builder(Path.of(a[0])).parallelism(threads).build();
        Set<DiseaseDatabase> dbs = Set.of(DiseaseDatabase.OMIM, DiseaseDatabase.DECIPHER);   // CLI default
        List<TermId> ids = lirical.phenotypeService().diseases().hpoDiseases()
                .map(d -> d.id()).filter(id -> dbs.stream().anyMatch(db -> id.getPrefix().equals(db.prefix())))
                .collect(Collectors.toList());
        AnalysisOptions opts = AnalysisOptions.builder()
                .genomeBuild(GenomeBuild.HG38).transcriptDatabase(TranscriptDatabase.REFSEQ)
                .setDiseaseDatabases(dbs).useGlobal(false).useStrictPenalties(false)
                .variantDeleteriousnessThreshold(0.8f).defaultVariantBackgroundFrequency(0.1)
                .includeDiseasesWithNoDeleteriousVariants(true)
                .pretestProbability(PretestDiseaseProbabilities.uniform(ids)).build();
        GeneIdentifiers geneIds = lirical.phenotypeService().associationData().getGeneIdentifiers();
        GenomicAssembly asm = GenomicAssemblies.GRCh38p13();

        // patient -> gene symbol -> variants
        Map<String, Map<String, List<LiricalVariant>>> byPatient = new HashMap<>();
        int unknownGenes = 0, nVar = 0;
        List<String> vlines = Files.readAllLines(Path.of(a[2]));
        for (String line : vlines.subList(1, vlines.size())) {
            if (line.isBlank()) continue;
            String[] f = line.split("\t", -1);
            String pid = f[0], sym = f[1];
            if (geneIds.geneIdBySymbol(sym).isEmpty()) { unknownGenes++; continue; }
            Contig contig = asm.contigByName("chr" + f[2]);
            if (contig == null || contig.isUnknown()) contig = asm.contigByName(f[2]);
            int pos = Integer.parseInt(f[3]);
            int alt = Integer.parseInt(f[6]);
            GenomicVariant gv = GenomicVariant.of(contig, ".", Strand.POSITIVE, CoordinateSystem.oneBased(), pos, f[4], f[5]);
            GenotypedVariant gtv = GenotypedVariant.of(GenomeBuild.HG38, gv,
                    List.of(SampleAlleleCount.of(pid, AlleleCount.of(2 - alt, alt))), true);
            VariantMetadata meta = VariantMetadata.of(Float.parseFloat(f[7]), Float.parseFloat(f[8]), null);
            byPatient.computeIfAbsent(pid, k -> new HashMap<>()).computeIfAbsent(sym, k -> new ArrayList<>())
                    .add(LiricalVariant.of(gtv, List.of(), meta));
            nVar++;
        }
        System.err.printf("%d variants loaded, %d in genes LIRICAL doesn't know%n", nVar, unknownGenes);

        List<String> jobs = Files.readAllLines(Path.of(a[1]));
        long t0 = System.currentTimeMillis();
        try (PrintWriter out = new PrintWriter(Files.newBufferedWriter(Path.of(a[3])))) {
            out.println("patient\trank\tdisease\tlog10_lr\tposttest");
            int n = 0;
            for (String line : jobs) {
                if (line.isBlank() || line.startsWith("patient\t")) continue;
                String[] f = line.split("\t", -1);
                Age age = f[1].isBlank() ? null : Age.of((int) Double.parseDouble(f[1]),
                        (int) Math.round((Double.parseDouble(f[1]) % 1) * 12) % 12, 0);
                Sex sex = f[2].equals("FEMALE") ? Sex.FEMALE : f[2].equals("MALE") ? Sex.MALE : Sex.UNKNOWN;
                List<Gene2Genotype> g2g = new ArrayList<>();
                for (Map.Entry<String, List<LiricalVariant>> e : byPatient.getOrDefault(f[0], Map.of()).entrySet()) {
                    GeneIdentifier gid = geneIds.geneIdBySymbol(e.getKey()).get();
                    g2g.add(Gene2Genotype.of(gid, e.getValue(), 0));
                }
                GenesAndGenotypes gg = GenesAndGenotypes.of(List.of(f[0]), g2g);
                AnalysisData data = AnalysisData.of(f[0], age, sex, terms(f[3]), terms(f[4]), gg);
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
