import org.pathvisio.libgpml.model.PathwayModel;
import org.pathvisio.libgpml.model.GPML2013aWriter;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.Stream;

/**
 * Convert GPML2021 (as produced by Cyc_to_wiki) down to GPML2013a so files can
 * be opened in classic PathVisio 3.x.
 *
 * Usage:
 *   java Convert2013a <in.gpml> <out.gpml>      # single file
 *   java Convert2013a <inDir>   <outDir>        # whole tree (mirrors structure)
 *
 * Note: GPML2013a has no equivalent for some GPML2021-only constructs
 * (e.g. taxonomy AnnotationRef on DataNodes); those are dropped on downgrade.
 * Per-file failures are counted and reported, not fatal to the batch.
 */
public class Convert2013a {
    public static void main(String[] args) throws Exception {
        if (args.length != 2) {
            System.err.println("Usage: java Convert2013a <in(.gpml|dir)> <out(.gpml|dir)>");
            System.exit(2);
        }
        File in = new File(args[0]);
        Path outRoot = Paths.get(args[1]);

        Path inRoot;
        List<Path> files;
        if (in.isDirectory()) {
            inRoot = in.toPath();
            try (Stream<Path> s = Files.walk(inRoot)) {
                files = s.filter(p -> p.toString().toLowerCase().endsWith(".gpml"))
                         .sorted().collect(Collectors.toList());
            }
        } else {
            inRoot = in.getParentFile() != null ? in.getParentFile().toPath() : Paths.get(".");
            files = new ArrayList<>();
            files.add(in.toPath());
        }

        int ok = 0, fail = 0;
        List<String> failures = new ArrayList<>();
        for (Path p : files) {
            Path rel = inRoot.relativize(p);
            Path outPath = in.isDirectory() ? outRoot.resolve(rel) : outRoot;
            try {
                if (outPath.getParent() != null) Files.createDirectories(outPath.getParent());
                PathwayModel pm = new PathwayModel();
                pm.readFromXml(p.toFile(), false);                          // read GPML2021
                GPML2013aWriter.GPML2013aWRITER.writeToXml(pm, outPath.toFile(), false); // write GPML2013a
                ok++;
            } catch (Throwable t) {
                fail++;
                failures.add(rel + " :: " + t.getClass().getSimpleName() + ": " + t.getMessage());
            }
        }
        System.out.println("=== Convert2013a summary ===");
        System.out.println("Total: " + files.size() + "  OK: " + ok + "  Failed: " + fail);
        if (!failures.isEmpty()) {
            System.out.println("--- failures (first 30) ---");
            failures.stream().limit(30).forEach(f -> System.out.println("  " + f));
        }
    }
}
