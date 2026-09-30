import org.pathvisio.libgpml.model.PathwayModel;
import java.io.File;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;

/** Validate every *.gpml under a directory with libGPML (GPML2013a XSD, validate=true),
 *  in one JVM. Prints PASS/FAIL counts and the first failures. */
public class ValidateGpmlDir {
    public static void main(String[] args) throws Exception {
        Path root = Paths.get(args[0]);
        List<Path> files;
        try (Stream<Path> s = Files.walk(root)) {
            files = s.filter(p -> p.toString().toLowerCase().endsWith(".gpml"))
                     .sorted().collect(Collectors.toList());
        }
        int ok = 0, fail = 0;
        List<String> failures = new ArrayList<>();
        for (Path p : files) {
            try {
                PathwayModel pm = new PathwayModel();
                pm.readFromXml(p.toFile(), true);   // validate=true
                ok++;
            } catch (Throwable t) {
                fail++;
                failures.add(p.getFileName() + " :: " + t.getClass().getSimpleName() + ": " + t.getMessage());
            }
        }
        System.out.println("XSD VALIDATION: TOTAL=" + files.size() + " PASS=" + ok + " FAIL=" + fail);
        failures.stream().limit(20).forEach(f -> System.out.println("  " + f));
    }
}
