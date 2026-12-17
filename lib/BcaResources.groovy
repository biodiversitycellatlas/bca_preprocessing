/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Input-size dependent resource requests
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Groovy classes under lib/ are added to the pipeline classpath automatically, so
    every module can call these without an include.

    A `withLabel:` tier has to be sized for the largest dataset the label will ever
    see, and every smaller task then reserves that same amount and leaves most of it
    idle. Where a process's memory provably tracks the size of its own input, a
    closure over that size tracks with it instead.

    The coefficients are not hard-coded here. They live in `params.dynamic_memory`,
    measured from previous runs by `bin/resource_efficiency.py --dynamic`, so
    retuning never means editing a module. With no entry for a process, the cap is
    returned unchanged and the process behaves exactly as its label always did.

    Time follows the same model for the steps that stream their reads
    (`params.dynamic_time`, `scaledTime()`), and `tieredCpus()` steps a thread count
    up above an input size (`params.dynamic_cpus`).

    The same allocation also has to be divided up *inside* a task: `bamSortRam()`
    turns it into STAR's `--limitBAMsortRAM`, so that arithmetic lives here under
    unit test rather than inside the module.

    See docs/RESOURCE_TUNING.md.
----------------------------------------------------------------------------------------
*/

import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths

class BcaResources {

    /**
     * The file a staged input actually stands for.
     *
     * Inside a process -- in a directive exactly as much as in the script block --
     * Nextflow does not hand over the path it read the input from. It hands over a
     * `TaskPath`: a Path whose name is the name the file will be staged under, and
     * whose file system provider is not the one that owns the file. Every
     * `java.nio.file.Files` call on such a path raises ProviderMismatchException, so
     * a size read straight off it comes back as 0 and the request quietly collapses
     * onto the label -- the exact silent failure this class exists to avoid.
     *
     * `toRealPath()` is the way back to the file itself. On an ordinary Path it is a
     * harmless no-op, and anything that refuses it is returned untouched.
     */
    static Path realPath(Path path) {
        try {
            return path.toRealPath()
        }
        catch (Exception ignored) {
            return path
        }
    }

    /**
     * Bytes of one staged input, whatever shape it arrives in.
     *
     * Deliberately avoids Groovy's `size()` extension on Path: this runs while the
     * directive is being evaluated, and a missing or unreadable input must yield 0
     * rather than throw, or the whole run dies before a single task is submitted.
     * (`size()` would also read a directory as 0, which is what a genome index is.)
     */
    static long fileSize(Object entry) {
        try {
            if (entry == null) {
                return 0L
            }
            Path path
            if (entry instanceof Path) {
                path = realPath((Path) entry)
            }
            else if (entry instanceof File) {
                path = ((File) entry).toPath()
            }
            else {
                path = Paths.get(entry.toString())
            }
            return Files.isDirectory(path) ? directorySize(path) : Files.size(path)
        }
        catch (Exception ignored) {
            return 0L
        }
    }

    /**
     * Recursive byte count, so a staged matrix directory measures its contents. Each file
     * counts with its sizeWeight(), so a directory of gzipped matrices measures as plain.
     */
    static long directorySize(Path root) {
        long total = 0L
        try {
            Files.walk(root).withCloseable { stream ->
                for (Path path : stream) {
                    try {
                        if (!Files.isDirectory(path)) {
                            total += (long) (Files.size(path) * sizeWeight(path))
                        }
                    }
                    catch (Exception ignored) {
                    }
                }
            }
        }
        catch (Exception ignored) {
        }
        return total
    }

    /**
     * Total bytes across a single input or a collection of them.
     *
     * Recurses, because a multi-file input (a `path` that received a collected list)
     * reaches the directive as a list of its own, so `[star_logs, cell_stats]` is a list
     * of lists. Read as one entry, such a list measures as 0.
     */
    static long totalBytes(Object files) {
        long total = 0L
        if (files instanceof Collection) {
            for (Object entry : (Collection) files) {
                total += totalBytes(entry)
            }
        }
        else if (files instanceof Object[]) {
            for (Object entry : (Object[]) files) {
                total += totalBytes(entry)
            }
        }
        else {
            total = (long) (fileSize(files) * sizeWeight(files))
        }
        return total
    }

    /**
     * Unaligned CRAM holds the same reads in fewer bytes than the gzipped FASTQs every
     * size-scaled spec is calibrated on, so it counts at about their size (BAM uses the
     * same deflate compression as gzip and counts as it is).
     */
    static final double CRAM_TO_FASTQ_GZ = 2.0d

    /**
     * The count matrices and their barcode and feature lists are gzipped (lib/StarsoloMatrix.groovy),
     * while every matrix-scaled spec is calibrated on their plain bytes, which is also closer to
     * what a step holds once it has read them. A gzipped one counts at its plain size, by the
     * median plain/gzip -6 ratio measured on STARsolo output (fly 10x at 30M read pairs and
     * two SPLiT-seq libraries, Dec 2026): matrices 3.2-4.5 (median 3.9; raw ones 3.8-4.5),
     * barcode and feature lists 2.7-9.4 (median 5.4; a whitelist-long raw barcode list 6.3
     * for 10x, 9.4 for SPLiT-seq). Only these exact names: other .tsv.gz files
     * (CALC_READ_METRICS' barcode reads) are calibrated as they are. The doublet callers' 10x
     * directories were gzipped already; their anchors were scaled by the same ratio.
     */
    static final double MTX_GZ_TO_MTX = 3.9d
    static final double TSV_GZ_TO_TSV = 5.4d

    static double sizeWeight(Object entry) {
        String name = entry == null ? '' : (entry instanceof Path ? ((Path) entry).fileName?.toString() : entry.toString())
        name = name?.toLowerCase() ?: ''
        if (name.endsWith('.cram')) {
            return CRAM_TO_FASTQ_GZ
        }
        if (name.endsWith('.mtx.gz')) {
            return MTX_GZ_TO_MTX
        }
        if (name == 'barcodes.tsv.gz' || name == 'features.tsv.gz') {
            return TSV_GZ_TO_TSV
        }
        return 1.0d
    }

    /**
     * The entries of an input that are not gzip-compressed.
     *
     * For a step whose cost lies in compressing plain FASTQs: MERGE_FASTQS appends a
     * gzipped input as it is (cat) but runs pigz over a plain one, which on one thread
     * is ~20-40 MB/s. Its threads and time limit follow these bytes, not the total.
     * Like the module, it reads the gzip magic bytes (1f 8b) rather than the name, so
     * a mislabelled file is judged by what it holds. Flattens nested lists the way
     * totalBytes() does. A file that cannot be read counts as plain: more time than
     * needed is the safe side of the guess. A directory or null is left out.
     */
    static List<Object> plainInputs(Object files) {
        List<Object> found = []
        if (files instanceof Collection) {
            for (Object entry : (Collection) files) {
                found.addAll(plainInputs(entry))
            }
        }
        else if (files instanceof Object[]) {
            for (Object entry : (Object[]) files) {
                found.addAll(plainInputs(entry))
            }
        }
        else if (files != null && !isGzipped(files)) {
            found << files
        }
        return found
    }

    /** Whether a file starts with the gzip magic bytes. False when it cannot be read. */
    static boolean isGzipped(Object entry) {
        try {
            Path path
            if (entry instanceof Path) {
                path = realPath((Path) entry)
            }
            else if (entry instanceof File) {
                path = ((File) entry).toPath()
            }
            else {
                path = Paths.get(entry.toString())
            }
            if (Files.isDirectory(path)) {
                // Not a FASTQ for pigz, so it must not count as plain input
                return true
            }
            byte[] head = new byte[2]
            int read = 0
            Files.newInputStream(path).withCloseable { stream ->
                read = stream.read(head, 0, 2)
                if (read == 1) {
                    int next = stream.read()
                    if (next >= 0) {
                        head[1] = (byte) next
                        read = 2
                    }
                }
            }
            return read == 2 && (head[0] & 0xff) == 0x1f && (head[1] & 0xff) == 0x8b
        }
        catch (Exception ignored) {
            return false
        }
    }

    /**
     * The files directly inside a staged directory whose name ends with `suffix`.
     *
     * For an input of which only some files are held in memory: a Kraken2 database
     * loads its `*.k2d` files, while a database built in place may also hold the
     * `library/` and `taxonomy/` it was built from, many times larger. Anything that
     * cannot be listed yields an empty list, which measures as 0.
     */
    static List<Path> filesEndingWith(Object dir, String suffix) {
        List<Path> found = []
        try {
            Path path = dir instanceof Path ? realPath((Path) dir) : Paths.get(dir.toString())
            Files.list(path).withCloseable { stream ->
                for (Path entry : stream) {
                    if (entry.fileName.toString().endsWith(suffix) && !Files.isDirectory(entry)) {
                        found << entry
                    }
                }
            }
        }
        catch (Exception ignored) {
        }
        return found
    }

    /**
     * The files at `relPaths` under a staged directory, those that exist.
     *
     * For a directory of which a step reads only named files: STARsolo's raw/ holds
     * matrix.mtx.gz next to every UniqueAndMult-*.mtx.gz, and only the analysed one is loaded;
     * a Solo.out directory holds every feature's matrices. A path that is absent or a
     * directory is left out, and anything that cannot be resolved yields an empty list,
     * which measures as 0. StarsoloMatrix.candidates() gives each name gzipped and plain,
     * so results published before gzipping measure too.
     */
    static List<Path> filesIn(Object dir, List relPaths) {
        List<Path> found = []
        try {
            Path path = dir instanceof Path ? realPath((Path) dir) : Paths.get(dir.toString())
            for (Object rel : relPaths) {
                if (!rel) {
                    continue
                }
                Path entry = path.resolve(rel.toString())
                if (Files.isRegularFile(entry)) {
                    found << entry
                }
            }
        }
        catch (Exception ignored) {
        }
        return found
    }

    /**
     * A memory request scaled from the size of a process's own input.
     *
     * The model is anchored on a measured point rather than an abstract
     * coefficient, because an anchor is something a reader can sanity-check:
     * at `ref_gb` of input the process needed `mem_gb`, and from there memory grows
     * as size**exponent.
     *
     * @param spec    params.dynamic_memory entry: exponent, ref_gb, mem_gb and
     *                optionally floor_gb and cap_gb. Null or incomplete means
     *                "not measured".
     * @param files   The input this process's memory scales with.
     * @param attempt task.attempt, so the retry ladder still escalates.
     * @param labelGb The process's own label tier, in GB. Used verbatim when there
     *                is no spec, which is what makes an unmeasured process behave
     *                exactly as before, and as the ceiling unless the spec raises it
     *                with `cap_gb` -- which it must whenever a process was already
     *                close to exhausting its tier.
     * @param residentFiles Optional. Input the process must hold in memory
     *                regardless of how much data it processes -- a genome index,
     *                typically. Its size is not scaled; it raises the floor, so a
     *                small input paired with a large reference can never be handed
     *                less memory than the reference alone needs. Without this,
     *                scaling STARSOLO_ALIGN on read volume alone would hand a small
     *                sample a request too small to load the index at all.
     * @return A memory string such as "24 GB", which Nextflow parses.
     */
    static String scaledMemory(Map spec, Object files, int attempt, Number labelGb,
                               Object residentFiles = null, Number defaultFloorGb = 1) {
        int gb = Math.max(1, labelGb as int)

        if (spec && spec.exponent != null && spec.ref_gb && spec.mem_gb) {
            int cap = Math.max(1, (spec.cap_gb ?: labelGb) as int)
            Double estimate = powerLaw(spec, 'mem_gb', totalBytes(files))
            // Null means the input could not be measured. Falling through to the
            // label is the safe reading: it is the behaviour it already had.
            if (estimate != null) {
                int floor = Math.max(1, (spec.floor_gb ?: defaultFloorGb) as int)
                if (residentFiles != null) {
                    long residentBytes = totalBytes(residentFiles)
                    if (residentBytes > 0L) {
                        double factor = (spec.resident_factor ?: 1.3d) as double
                        double residentGb = (residentBytes / (1024.0d * 1024.0d * 1024.0d)) * factor
                        floor = Math.max(floor, (int) Math.ceil(residentGb))
                    }
                }

                gb = Math.min(Math.max((int) Math.ceil(estimate), floor), cap)
            }
        }

        return "${gb * Math.max(1, attempt)} GB"
    }

    /**
     * The anchored power law shared by the scaled requests: at `ref_gb` of input the
     * process needed `spec[valueKey]`, and from there it grows as size**exponent.
     * Null when the input measured 0 bytes, which means it could not be measured.
     */
    private static Double powerLaw(Map spec, String valueKey, long bytes) {
        if (bytes <= 0L) {
            return null
        }
        double inputGb = bytes / (1024.0d * 1024.0d * 1024.0d)
        return (spec[valueKey] as double) *
                Math.pow(inputGb / (spec.ref_gb as double), spec.exponent as double)
    }

    /**
     * A time limit scaled from the size of a process's own input.
     *
     * The streaming FASTQ and BAM steps take time in proportion to the reads they
     * pass over, so a fixed limit sized for an ordinary sample kills a deep one
     * halfway through. Same anchored model as scaledMemory(): at `ref_gb` of input
     * the process took `time_h` hours.
     *
     * Unlike memory, the floor defaults to the label rather than to a token minimum:
     * an entry without `floor_h` can lengthen a limit but never shorten one, so a
     * step that was finishing in time keeps finishing in time.
     *
     * @param spec       params.dynamic_time entry: exponent, ref_gb, time_h and
     *                   optionally floor_h and cap_h. Null or incomplete means
     *                   "not measured".
     * @param files      The input this process's run time scales with.
     * @param attempt    task.attempt, so the retry ladder still escalates.
     * @param labelHours The process's current limit, in hours (0.75 for 45 min). Used
     *                   verbatim when there is no spec, and as the ceiling unless the
     *                   spec raises it with `cap_h`.
     * @return A duration string in whole minutes, such as "45m", which Nextflow parses.
     */
    static String scaledTime(Map spec, Object files, int attempt, Number labelHours) {
        double label = Math.max(1.0d / 60.0d, labelHours as double)
        double hours = label

        if (spec && spec.exponent != null && spec.ref_gb && spec.time_h) {
            Double estimate = powerLaw(spec, 'time_h', totalBytes(files))
            if (estimate != null) {
                double floor = (spec.floor_h ?: label) as double
                double cap = (spec.cap_h ?: label) as double
                hours = Math.min(Math.max(estimate, floor), cap)
            }
        }

        long minutes = Math.max(1L, (long) Math.ceil(hours * 60.0d - 1e-9d))
        return "${minutes * Math.max(1, attempt)}m"
    }

    /**
     * A CPU count that steps up above an input size.
     *
     * For a multi-threaded tool whose wall time is worth buying down on a large input
     * but not a small one. The spec is `[above_gb: X, cpus: N]`; with no threshold set,
     * or an input that cannot be measured, the request is `baseCpus`, as before.
     *
     * The modules pass attempt 1: a retry follows a memory or wall-time kill, which more
     * CPUs do not fix, so the count stays the same (see attemptMemory()/attemptTime()).
     *
     * @return The CPU count, multiplied by `attempt`.
     */
    static int tieredCpus(Map spec, Object files, int attempt, int baseCpus) {
        int cpus = Math.max(1, baseCpus)
        // instanceof rather than != null: a ConfigObject answers a missing key with an
        // empty ConfigObject, not null.
        if (spec && spec.above_gb instanceof Number && spec.cpus instanceof Number) {
            long bytes = totalBytes(files)
            double threshold = (spec.above_gb as double) * 1024.0d * 1024.0d * 1024.0d
            if (bytes > 0L && bytes > threshold) {
                cpus = Math.max(1, spec.cpus as int)
            }
        }
        return cpus * Math.max(1, attempt)
    }

    /**
     * The first attempt's time limit from the run time of an earlier STAR pass over the
     * same reads, where there is one.
     *
     * A GeneExt re-mapping follows a pass that mapped the same reads to the same genome
     * (the bam_only GeneExt input pass, or the standard run). On genoa64 the re-mapping
     * took 1.2-1.4x that pass's time in every sample, while minutes per GB of FASTQ
     * varied 5x between samples of one run (hoihon01, 23 Nov 2026). The measured time
     * is the better predictor, so it replaces the size model whenever it is known.
     *
     * @param spec         params.dynamic_time entry; its `prior_factor` sets the margin,
     *                     `floor_h` and `cap_h` clamp the result. Without `prior_factor`
     *                     the fallback is returned.
     * @param priorMinutes The earlier pass's run time in minutes, or null.
     * @param fallback     The size-based limit (scaledTime() at attempt 1).
     * @return A duration string in whole minutes, such as "340m".
     */
    static String priorTime(Map spec, Object priorMinutes, String fallback) {
        if (!(priorMinutes instanceof Number) || (priorMinutes as double) <= 0d ||
                !spec || !(spec.prior_factor instanceof Number)) {
            return fallback
        }
        double hours = (priorMinutes as double) * (spec.prior_factor as double) / 60.0d
        if (spec.floor_h instanceof Number) {
            hours = Math.max(hours, spec.floor_h as double)
        }
        if (spec.cap_h instanceof Number) {
            hours = Math.min(hours, spec.cap_h as double)
        }
        long minutes = Math.max(1L, (long) Math.ceil(hours * 60.0d - 1e-9d))
        return "${minutes}m".toString()
    }

    /** STAR's "Mon dd HH:mm:ss" stamps in Log.final.out; they carry no year. */
    private static final java.time.format.DateTimeFormatter STAR_STAMP =
        java.time.format.DateTimeFormatter.ofPattern('yyyy MMM d HH:mm:ss', Locale.ENGLISH)

    /**
     * Minutes from "Started job on" to "Finished on" in a STAR Log.final.out, rounded
     * up. Null when the file cannot be read or either stamp is missing or unparseable.
     * A run across New Year shows a finish before its start, and gets a year added.
     */
    static Integer starElapsedMinutes(Object logFinal) {
        try {
            Path path = logFinal instanceof Path ? realPath((Path) logFinal) : Paths.get(logFinal.toString())
            String started = null
            String finished = null
            for (String line : Files.readAllLines(path)) {
                int bar = line.indexOf('|')
                if (bar < 0) {
                    continue
                }
                String key = line.substring(0, bar).trim()
                String value = line.substring(bar + 1).trim().replaceAll(/\s+/, ' ')
                if (key == 'Started job on') {
                    started = value
                }
                else if (key == 'Finished on') {
                    finished = value
                }
            }
            if (!started || !finished) {
                return null
            }
            // A leap year, so a run on 29 Feb parses
            def start = java.time.LocalDateTime.parse("2000 ${started}".toString(), STAR_STAMP)
            def end   = java.time.LocalDateTime.parse("2000 ${finished}".toString(), STAR_STAMP)
            if (end.isBefore(start)) {
                end = end.plusYears(1)
            }
            long seconds = java.time.Duration.between(start, end).seconds
            return (int) Math.max(1L, (long) Math.ceil(seconds / 60.0d))
        }
        catch (Exception ignored) {
            return null
        }
    }

    /** Exit statuses whose retry needs only more time (SLURM wall-time kill on CRG's genoa64). */
    static final List<Integer> TIME_EXIT_CODES = [140]

    /** What STARSOLO_ALIGN exits with when STAR stops with "not enough memory for BAM
     *  sorting": its largest sort bin is above --limitBAMsortRAM. STAR's own exit, 102,
     *  is also its exit for a bad parameter, which a retry would not mend. 75 is
     *  EX_TEMPFAIL, "try again later". */
    static final int STAR_SORT_EXIT_CODE = 75

    /** Exit statuses whose retry needs only more memory (SIGKILL from the cgroup OOM
     *  killer, and STAR's sort budget falling short, STAR_SORT_EXIT_CODE). */
    static final List<Integer> MEMORY_EXIT_CODES = [137, STAR_SORT_EXIT_CODE]

    /** A field of `task.previousTrace` (a TraceRecord), or of a Map standing in for one. */
    private static Object traceField(Object trace, String name) {
        try {
            return trace?.get(name)
        }
        catch (Exception ignored) {
            return null
        }
    }

    /**
     * Whether a retry after `previous` should grow `resource` ('memory' or 'time').
     * A wall-time kill grows only time, an out-of-memory kill only memory, and any
     * other failure both, as a plain `x task.attempt` ladder would.
     *
     * The last attempt after an earlier retry (`finalRetry`, see isFinalRetry()) grows
     * both, whatever the failure: a task that has already failed twice may need the
     * other resource as well, and there is no attempt left to find out. A mapping that
     * timed out twice at 13 GB was given 7 h but still 13 GB, and its third attempt
     * was OOM-killed while sorting the BAM.
     */
    static boolean retryGrows(Object previous, String resource, boolean finalRetry = false) {
        if (finalRetry) {
            return true
        }
        Object exit = traceField(previous, 'exit')
        int code = exit instanceof Number ? (exit as int) : -1
        if (code in TIME_EXIT_CODES) {
            return resource == 'time'
        }
        if (code in MEMORY_EXIT_CODES) {
            return resource == 'memory'
        }
        return true
    }

    /**
     * Whether `task` is on its last attempt after at least one earlier retry: attempt 3
     * or later, and the attempt after which `maxRetries` allows no more. A process
     * with a single retry never qualifies, so its one retry stays selective. Reads
     * `task.attempt` and `task.maxRetries` (Nextflow resolves the latter in directive
     * closures, 1 by default); false when either is missing.
     */
    static boolean isFinalRetry(Object task) {
        try {
            Object attempt = task?.attempt
            Object max = task?.maxRetries
            if (!(attempt instanceof Number) || !(max instanceof Number)) {
                return false
            }
            int a = attempt as int
            return a >= 3 && a >= (max as int) + 1
        }
        catch (Exception ignored) {
            return false
        }
    }

    /**
     * Memory for an attempt, from the previous attempt's request and how it failed:
     * doubled after an out-of-memory kill or an unrecognised failure, kept after a
     * wall-time kill. Attempt 1, or a previous trace without a request, gets
     * `first x attempt`, the plain ladder.
     *
     * @param previous `task.previousTrace` (null on attempt 1).
     * @param attempt  task.attempt.
     * @param first    The attempt-1 request, such as "8 GB".
     * @param finalRetry The last attempt after an earlier retry: grows whatever the failure.
     */
    static String retryMemory(Object previous, int attempt, String first, boolean finalRetry = false) {
        long prev = asBytes(traceField(previous, 'memory'))
        if (attempt <= 1 || prev <= 0L) {
            long bytes = asBytes(first) * Math.max(1, attempt)
            return "${bytes.intdiv(1024L * 1024L)} MB".toString()
        }
        long bytes = retryGrows(previous, 'memory', finalRetry) ? prev * 2L : prev
        return "${bytes.intdiv(1024L * 1024L)} MB".toString()
    }

    /**
     * Time for an attempt, the counterpart of retryMemory(): doubled after a wall-time
     * kill or an unrecognised failure, kept after an out-of-memory kill.
     *
     * @param first The attempt-1 limit, such as "131m".
     * @param finalRetry The last attempt after an earlier retry: grows whatever the failure.
     */
    static String retryTime(Object previous, int attempt, String first, boolean finalRetry = false) {
        long prev = asMillis(traceField(previous, 'time'))
        long millis
        if (attempt <= 1 || prev <= 0L) {
            millis = asMillis(first) * Math.max(1, attempt)
        }
        else {
            millis = retryGrows(previous, 'time', finalRetry) ? prev * 2L : prev
        }
        long minutes = Math.max(1L, (long) Math.ceil(millis / 60000.0d))
        return "${minutes}m".toString()
    }

    /**
     * A module's memory directive: `memory { BcaResources.attemptMemory(task, first) }`,
     * where `first` is the attempt-1 request ("2 GB", or scaledMemory(..., 1, ...)).
     * Retries follow retryMemory(): doubled after exit 137 or an unrecognised failure,
     * kept after a wall-time kill, except on the last attempt after an earlier retry,
     * which doubles it in any case.
     */
    static String attemptMemory(Object task, String first) {
        int attempt = Math.max(1, (task?.attempt ?: 1) as int)
        return retryMemory(attempt > 1 ? task.previousTrace : null, attempt, first, isFinalRetry(task))
    }

    /** The time directive's counterpart of attemptMemory(), with `first` such as "30m" or "4h". */
    static String attemptTime(Object task, String first) {
        int attempt = Math.max(1, (task?.attempt ?: 1) as int)
        return retryTime(attempt > 1 ? task.previousTrace : null, attempt, first, isFinalRetry(task))
    }

    private static final Map<String, Long> TIME_UNIT_MILLIS = [
        ms: 1L, s: 1000L, m: 60000L, h: 3600000L, d: 86400000L
    ]

    /**
     * Milliseconds from a Duration (`task.time`), a plain number, or a string with one
     * number and unit such as "131m" or "4h" (the form scaledTime() writes).
     */
    static long asMillis(Object value) {
        if (value == null) {
            return 0L
        }
        if (value instanceof Number) {
            return ((Number) value).longValue()
        }
        if (!(value instanceof CharSequence)) {
            try {
                // nextflow.util.Duration, by duck typing as in asBytes()
                return value.toMillis() as long
            }
            catch (Exception ignored) {
            }
        }
        def m = value.toString().trim() =~ /^(\d+(?:\.\d+)?)\s*(ms|s|m|h|d)?$/
        if (!m.matches()) {
            return 0L
        }
        long unit = TIME_UNIT_MILLIS[m.group(2) ?: 'ms']
        return (long) Math.round((m.group(1) as double) * unit)
    }

    /** Bytes from a MemoryUnit (`task.memory`), a plain number, or a numeric string. */
    static long asBytes(Object value) {
        if (value == null) {
            return 0L
        }
        if (value instanceof Number) {
            return ((Number) value).longValue()
        }
        try {
            // MemoryUnit, reached by duck typing rather than an import, so this
            // class stays compilable without Nextflow on the classpath.
            return value.toBytes() as long
        }
        catch (Exception ignored) {
        }
        // A string such as "8 GB", the form scaledMemory() writes, or a bare byte count
        def m = value.toString().trim().toUpperCase() =~ /^(\d+(?:\.\d+)?)\s*(B|KB|MB|GB|TB)?$/
        if (!m.matches()) {
            return 0L
        }
        long unit = MEMORY_UNIT_BYTES[m.group(2) ?: 'B']
        return (long) Math.round((m.group(1) as double) * unit)
    }

    /** Nextflow's units: KB, MB and GB mean KiB, MiB and GiB. */
    private static final Map<String, Long> MEMORY_UNIT_BYTES = [
        B: 1L, KB: 1024L, MB: 1048576L, GB: 1073741824L, TB: 1099511627776L
    ]

    private static final long GIB = 1024L * 1024 * 1024

    /** What STAR holds besides the index and the sort buffer when no estimate from the
     *  input is configured (`held_per_gb`): alignment buffers, the solo structures, and
     *  the usual container overhead. Also the least the estimate may give. */
    private static final long BAMSORT_SLACK_BYTES = 4L * GIB

    /** Asked for instead of a negative budget when the index alone fills the
     *  allocation, so that STAR fails with the figure it needs rather than on
     *  a number this file made up. */
    private static final long BAMSORT_FLOOR_BYTES = GIB

    /** The least sort budget a STAR memory request leaves room for, and per GB of
     *  input above that (`sort_per_gb` overrides). STAR stops with "not enough memory
     *  for BAM sorting" when its largest bin is above --limitBAMsortRAM (Log.out:
     *  "Max memory needed for sorting"). The largest bin was 0.75 GB for 13.5 GB of
     *  gzipped FASTQ (0.055 GB per GB), and 3.70e9 bytes for 25.4 GiB of MARS-seq
     *  (0.136 GB per GB): short reads put more BAM records in a GB of FASTQ. A first
     *  attempt's budget is about this least budget, because starMemory() asks for
     *  exactly index + held + this, and the margin in held_per_gb goes to the held
     *  memory, not to the sort. So this carries its own margin, about 1.5 times the
     *  larger figure. */
    private static final long SORT_MIN_BYTES = 2L * GIB
    private static final double SORT_PER_INPUT_GB = 0.2d

    /**
     * What a STARsolo run holds when it starts sorting the BAM, and the sort budget it
     * should be left at the least, from the size of its FASTQs.
     *
     * STAR sorts only after mapping and solo counting, and keeps the solo structures
     * (the per-read barcode and UMI it needs for the CB/UB tags) until the sort is done.
     * They grow with the number of reads: a 13.5 GB sample (Gene, GeneFull_Ex50pAS and
     * Velocyto, EM multimappers) still held 9.6 GB besides the index after solo
     * counting, where a fixed 4 GiB had been assumed, and was OOM-killed in the sort.
     *
     * @param spec       The process's dynamic_memory entry. `held_per_gb` is the GB
     *                   held per GB of input; without it, or with an unmeasurable
     *                   input, the fixed slack. `sort_per_gb` optional, see above.
     * @param inputFiles The FASTQs.
     * @return `[held: <bytes>, sortMin: <bytes>, note: <String>]`
     */
    static Map starSortPlan(Map spec, Object inputFiles) {
        long inputBytes = inputFiles != null ? totalBytes(inputFiles) : 0L
        double inputGb = inputBytes / (double) GIB
        double sortPerGb = (spec?.sort_per_gb instanceof Number) ? (spec.sort_per_gb as double) : SORT_PER_INPUT_GB
        long sortMin = Math.max(SORT_MIN_BYTES, (long) Math.ceil(sortPerGb * inputGb * GIB))
        if (!(spec?.held_per_gb instanceof Number) || inputBytes <= 0L) {
            return [held: BAMSORT_SLACK_BYTES, sortMin: sortMin,
                    note: "slack ${BAMSORT_SLACK_BYTES}".toString()]
        }
        long estimate = (long) Math.ceil((spec.held_per_gb as double) * inputGb * GIB)
        long held = Math.max(BAMSORT_SLACK_BYTES, estimate)
        return [held: held, sortMin: sortMin,
                note: "held ${held} (${spec.held_per_gb} x ${String.format(Locale.ROOT, '%.2f', inputGb)} GB input, at least ${BAMSORT_SLACK_BYTES})".toString()]
    }

    /**
     * STARSOLO_ALIGN's attempt-1 memory request: scaledMemory(), raised where needed
     * to the genome index, what STAR holds at sort time and the least sort budget
     * (starSortPlan()), within cap_gb. Without `held_per_gb` in `spec` it is
     * scaledMemory() unchanged.
     */
    static String starMemory(Map spec, Object inputFiles, Number labelGb, Object indexFiles) {
        String scaled = scaledMemory(spec, inputFiles, 1, labelGb, indexFiles)
        if (!(spec?.held_per_gb instanceof Number) || totalBytes(inputFiles) <= 0L) {
            return scaled
        }
        Map plan = starSortPlan(spec, inputFiles)
        long need = Math.max(0L, totalBytes(indexFiles)) + (plan.held as long) + (plan.sortMin as long)
        int needGb = (int) Math.ceil(need / (double) GIB)
        int scaledGb = (int) (asBytes(scaled) / GIB)
        int cap = Math.max(1, (spec.cap_gb ?: labelGb) as int)
        int gb = Math.max(scaledGb, Math.min(needGb, cap))
        return "${gb} GB".toString()
    }

    /**
     * STAR's `--limitBAMsortRAM`, in bytes.
     *
     * STAR sorts several bins at once (min(6, runThreadN) threads), and holds the bins
     * in flight to this total; it also stops if its largest single bin is above it.
     * Left at 0, STAR sets it from the size of the genome index, which has nothing to
     * do with the memory the job was given. The right budget is what remains of the
     * allocation once the index and what STAR still holds at sort time
     * (starSortPlan()) are accounted for, and at most half of what the index leaves:
     * a retry after an out-of-memory kill then gives the held memory half of the
     * extra, in case it was estimated low, where it used to go to the sort alone.
     *
     * @param override      params.star_limitBAMsortRAM. Anything above zero pins the
     *                      value and is used verbatim, which is how a user answers a
     *                      STAR error that names the exact figure it wants.
     * @param taskMemory    task.memory, the allocation to divide up. Absent, there is
     *                      nothing to derive from and STAR's own behaviour is left in
     *                      place.
     * @param residentFiles The genome index.
     * @param spec          The process's dynamic_memory entry (for `held_per_gb`), or null.
     * @param inputFiles    The FASTQs, or null.
     * @return `[bytes: <long>, note: <String>]` -- the value for STAR, and a
     *         one-line account of where it came from for the task log, so an OOM can
     *         be read back without re-deriving the arithmetic by hand.
     */
    static Map bamSortRam(Object override, Object taskMemory, Object residentFiles,
                          Map spec = null, Object inputFiles = null) {
        long pinned = asBytes(override)
        if (pinned > 0L) {
            return [bytes: pinned, note: "${pinned} pinned by params.star_limitBAMsortRAM".toString()]
        }

        long alloc = asBytes(taskMemory)
        if (alloc <= 0L) {
            return [bytes: 0L,
                    note: "0: no memory directive to derive from, leaving STAR its own default".toString()]
        }

        long indexBytes = totalBytes(residentFiles)
        long bytes
        String note
        if (indexBytes <= 0L) {
            // The index could not be measured. Guessing high here would get the job
            // OOM-killed, so take a conservative fraction of the allocation instead.
            bytes = (alloc * 60L).intdiv(100L)
            note = "${bytes}: genome index size unknown, using 60% of ${alloc}"
        }
        else {
            Map plan = starSortPlan(spec, inputFiles)
            long room = alloc - indexBytes
            long half = room.intdiv(2L)
            bytes = Math.min(room - (plan.held as long), half)
            note = "${bytes} = allocation ${alloc} - genome index ${indexBytes} - ${plan.note}" +
                   (bytes == half ? ", at most half of ${room}" : "")
            // An allocation set below starMemory() (a config override) leaves less
            // than the least sort budget. Give STAR that least anyway: running short
            // then ends in an out-of-memory kill, which is retried with more memory,
            // where a budget below STAR's largest bin stops it with an error that is not.
            long least = Math.min(plan.sortMin as long, half)
            if (bytes < least) {
                bytes = least
                note = "${bytes}: the least sort budget (${plan.sortMin}, at most half of ${room}); " +
                       "allocation ${alloc} - genome index ${indexBytes} - ${plan.note} leaves less"
            }
        }

        if (bytes < BAMSORT_FLOOR_BYTES) {
            // A genome index larger than the allocation leaves nothing to sort in.
            // Ask for a modest buffer rather than a negative one and let STAR report
            // the real shortfall -- its error names the exact figure needed.
            bytes = BAMSORT_FLOOR_BYTES
            note = "${bytes}: floored at 1 GB, the genome index and held memory leave no room in this allocation"
        }

        return [bytes: bytes, note: note.toString()]
    }
}
