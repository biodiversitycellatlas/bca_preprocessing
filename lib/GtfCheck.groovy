import java.nio.file.Files
import java.nio.file.Path
import java.util.zip.GZIPInputStream

/*
 * Startup checks on ref_gtf.
 *
 * GeneExt needs 'transcript' (or 'mRNA') records. The GENE_EXT task builds them from the
 * transcript_id of a GTF of exons only (bin/geneext_task.py add-transcripts), so only a GTF
 * in which no record carries a transcript_id cannot be used. That is found here, at
 * startup, instead of after the mapping GeneExt waits for.
 */
class GtfCheck {

    static final Set<String> TRANSCRIPT_TYPES = ['transcript', 'mRNA'] as Set

    /*
     * Why GeneExt cannot use this GTF, or null when it can. Reading stops at the first
     * transcript or mRNA record, or the first record with a transcript_id: in a usable GTF
     * that is one of the first lines.
     */
    static String geneextProblem(Path gtf, String param = 'ref_gtf') {
        InputStream input = Files.newInputStream(gtf)
        if (gtf.fileName.toString().endsWith('.gz')) {
            input = new GZIPInputStream(input)
        }
        int records = 0
        BufferedReader reader = new BufferedReader(new InputStreamReader(input, 'UTF-8'))
        try {
            String line
            while ((line = reader.readLine()) != null) {
                if (line.startsWith('#')) {
                    continue
                }
                String[] cols = line.split('\t', 9)
                if (cols.length < 9) {
                    continue
                }
                records++
                if (cols[2] in TRANSCRIPT_TYPES || cols[8] =~ /(^|;)\s*transcript_id\s/) {
                    return null
                }
            }
        } finally {
            reader.close()
        }
        return "perform_geneext: ${param} (${gtf}) has no 'transcript' or 'mRNA' records, and none of its " +
            "${records} records carries a transcript_id to build them from. GeneExt needs transcripts: " +
            "give ${param} a GTF with transcript records (gffread -T can write one from a GFF3), or set " +
            "perform_geneext = false."
    }
}
