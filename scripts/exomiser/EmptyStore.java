// Create an empty H2 MVStore file, as a stand-in for Exomiser's genome variant databases.
// Exomiser 15 refuses to start without a genome assembly, even for a phenotype-only analysis;
// phenotype-only analysis never reads variants, so an empty store is enough.
//   java -cp <h2 jar> EmptyStore.java <path.mv.db> [map names...]
import org.h2.mvstore.MVStore;

public class EmptyStore {
    public static void main(String[] a) {
        MVStore s = new MVStore.Builder().fileName(a[0]).open();
        for (int i = 1; i < a.length; i++) s.openMap(a[i]);
        s.commit();
        s.close();
    }
}
