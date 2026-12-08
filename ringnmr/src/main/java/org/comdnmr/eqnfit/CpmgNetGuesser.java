package org.comdnmr.eqnfit;

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;

import java.io.File;
import java.io.IOException;
import java.util.*;

/**
 * Parameter guesses for CPMG models from the cpmgnet ONNX network.
 *
 * Inputs follow the fitter's conventions:
 *   xValues[0][i] nu_CPMG, xValues[1][i] fieldX, xValues[2][i] fieldH, xValues[3][i] tau
 *   yValues[i]    R2,eff
 *   errValues[i]  error of yValues[i] (optional; see defaultSigma*)
 *   idNums[i]     experiment number of point i (0 .. nID-1)
 *   map[e][j]     parameter index used by experiment e for parameter type j
 *                 (j follows the equation's parameter order, e.g. kEx, pA, R2, deltaCPPM)
 *
 * The network works on one residue at a time (up to max_conditions fields). Experiments are
 * grouped into residues through the map: experiments that share the index of a residue-specific
 * parameter (any shared parameter other than kEx/pA, e.g. deltaCPPM) are the same residue.
 * All residues are run through the network in one batch.
 *
 * The result is a parameter vector in the fitter's layout (index = map value):
 *   - parameters used by several residues (e.g. a common kEx) are combined across residues as an
 *     inverse-variance weighted mean in the network's transformed space (log kEx, logit pA, ...);
 *   - residue-specific parameters come from that residue's prediction;
 *   - R2 for each experiment comes from the network's per-field R2.
 */
public class CpmgNetGuesser implements AutoCloseable {

    private static CpmgNetGuesser guesser = null;
    /** Rows of xValues. */
    public static final int X_NU = 0, X_FIELD_X = 1, X_FIELD_H = 2, X_TAU = 3;

    /** Runs the network: flat float inputs + shapes in, flat float outputs by name out. */
    public interface Inference extends AutoCloseable {
        Map<String, float[]> run(Map<String, float[]> inputs, Map<String, long[]> shapes) throws Exception;

        @Override
        default void close() throws Exception { }
    }

    /** Used when errValues is null: sigma_i = max(defaultSigmaAbs, defaultSigmaRel * |y_i|). */
    public double defaultSigmaAbs = 0.1;
    public double defaultSigmaRel = 0.02;
    /** Components below this weight are not used as candidate starting points. */
    public double weightCutoff = 0.05;

    private final Inference inference;
    private final int maxC, maxP, nComp;
    private final List<String> condFeatures = new ArrayList<>();
    private final Map<String, ModelInfo> models = new HashMap<>();

    // ------------------------------------------------------------------ setup

    /** Load cpmgnet.onnx and its sidecar cpmgnet.json (same path, .json extension). */
    public static CpmgNetGuesser fromOnnx(String onnxPath) throws Exception {
        String side = onnxPath.replaceAll("\\.onnx$", "") + ".json";
        return new CpmgNetGuesser(new File(side), new OnnxInference(onnxPath));
    }

    public static CpmgNetGuesser getGuesser() throws Exception {
        if (guesser == null) {
            guesser = fromOnnx("/Users/brucejohnson/nmrfx_models/cpmgnet.onnx");
        }
        return guesser;
    }

    public CpmgNetGuesser(File sidecarJson, Inference inference) throws IOException {
        this.inference = inference;
        JsonNode side = new ObjectMapper().readTree(sidecarJson);
        JsonNode xShape = side.get("inputs").get("shapes").get("x");
        maxC = xShape.get(1).asInt();
        maxP = xShape.get(2).asInt();
        nComp = side.get("mixture_components").asInt();
        for (JsonNode n : side.get("inputs").get("cond_features")) {
            condFeatures.add(n.asText());
        }
        for (JsonNode m : side.get("models")) {
            ModelInfo mi = new ModelInfo(m.get("name").asText());
            for (JsonNode p : m.get("shared")) {
                mi.shared.add(p.get("name").asText());
                mi.sharedT.add(new Transform(p));
            }
            for (JsonNode p : m.get("per_condition")) {
                mi.perCond.add(p.get("name").asText());
                mi.perCondT.add(new Transform(p));
            }
            models.put(mi.name.toLowerCase(), mi);
        }
    }

    @Override
    public void close() throws Exception {
        inference.close();
    }

    // ------------------------------------------------------------------ public API

    /** Best guess (highest-weight component for each residue). */
    public double[] guess(String model, String[] parNames, double[][] xValues, double[] yValues,
                          double[] errValues, int[][] map, int[] idNums, int nID) throws Exception {
        return guessCandidates(model, parNames, xValues, yValues, errValues, map, idNums, nID, 1).get(0);
    }

    /**
     * Up to maxCandidates parameter vectors for multi-start fitting. Candidate r uses each residue's
     * r-th highest-weight component (or its last one above weightCutoff if it has fewer), so
     * candidate 0 is the best guess. Every candidate is in the fitter's parameter layout.
     */
    public List<double[]> guessCandidates(String model, String[] parNames, double[][] xValues, double[] yValues,
                                          double[] errValues, int[][] map, int[] idNums, int nID,
                                          int maxCandidates) throws Exception {
        ModelInfo mi = models.get(model.toLowerCase());
        if (mi == null) {
            throw new IllegalArgumentException("network has no head for model " + model + "; has " + models.keySet());
        }
        int nTypes = map[0].length;
        if (parNames.length != nTypes) {
            throw new IllegalArgumentException("parNames has " + parNames.length + " names, map rows have " + nTypes);
        }

        // ---- parameter type j -> network output (shared index s, or per-condition index q)
        int[] sharedIdx = new int[nTypes], perCondIdx = new int[nTypes];
        boolean[] linksResidue = new boolean[nTypes];
        for (int j = 0; j < nTypes; j++) {
            sharedIdx[j] = indexOfIgnoreCase(mi.shared, parNames[j]);
            perCondIdx[j] = indexOfIgnoreCase(mi.perCond, parNames[j]);
            if (sharedIdx[j] < 0 && perCondIdx[j] < 0) {
                throw new IllegalArgumentException("parameter " + parNames[j] + " is not an output of network model "
                    + mi.name + " (shared " + mi.shared + ", per-condition " + mi.perCond + ")");
            }
            String n = parNames[j].toLowerCase();
            linksResidue[j] = sharedIdx[j] >= 0 && !n.equals("kex") && !n.equals("pa");
        }
        int nPar = 0;
        for (int[] row : map) {
            for (int v : row) {
                nPar = Math.max(nPar, v + 1);
            }
        }

        // ---- points of each experiment
        List<List<Integer>> points = new ArrayList<>();
        for (int e = 0; e < nID; e++) {
            points.add(new ArrayList<>());
        }
        for (int i = 0; i < yValues.length; i++) {
            points.get(idNums[i]).add(i);
        }

        // ---- group experiments into residues (union-find over residue-specific parameter indices)
        int[] parent = new int[nID];
        for (int e = 0; e < nID; e++) {
            parent[e] = e;
        }
        boolean anyLink = false;
        for (int j = 0; j < nTypes; j++) {
            if (!linksResidue[j]) {
                continue;
            }
            anyLink = true;
            for (int e1 = 0; e1 < nID; e1++) {
                for (int e2 = e1 + 1; e2 < nID; e2++) {
                    if (map[e1][j] == map[e2][j]) {
                        union(parent, e1, e2);
                    }
                }
            }
        }
        if (!anyLink) {                       // no residue-specific parameter: treat as one residue
            for (int e = 1; e < nID; e++) {
                union(parent, 0, e);
            }
        }
        Map<Integer, List<Integer>> groupMap = new LinkedHashMap<>();
        for (int e = 0; e < nID; e++) {
            if (!points.get(e).isEmpty()) {
                groupMap.computeIfAbsent(find(parent, e), k -> new ArrayList<>()).add(e);
            }
        }
        List<List<Integer>> groups = new ArrayList<>(groupMap.values());
        int B = groups.size();

        // ---- choose up to maxC experiments per residue (spread over field); map the rest to nearest field
        List<List<Integer>> used = new ArrayList<>();
        int[] condOf = new int[nID];          // condition slot used for experiment e's R2
        int[] groupOf = new int[nID];
        Arrays.fill(condOf, -1);
        for (int g = 0; g < B; g++) {
            List<Integer> exps = new ArrayList<>(groups.get(g));
            exps.sort(Comparator.comparingDouble(e -> xValues[X_FIELD_H][points.get(e).get(0)]));
            List<Integer> chosen = spread(exps, maxC);
            used.add(chosen);
            for (int e : exps) {
                groupOf[e] = g;
                double f = xValues[X_FIELD_H][points.get(e).get(0)];
                int best = 0;
                double bestD = Double.MAX_VALUE;
                for (int c = 0; c < chosen.size(); c++) {
                    double d = Math.abs(xValues[X_FIELD_H][points.get(chosen.get(c)).get(0)] - f);
                    if (d < bestD) {
                        bestD = d;
                        best = c;
                    }
                }
                condOf[e] = best;
            }
        }

        // ---- network inputs
        int F = condFeatures.size();
        float[] x = new float[B * maxC * maxP], y = new float[B * maxC * maxP];
        float[] sg = new float[B * maxC * maxP], pm = new float[B * maxC * maxP];
        float[] cf = new float[B * maxC * F], cm = new float[B * maxC];
        Arrays.fill(x, 1.0f);
        Arrays.fill(sg, 1.0f);
        boolean isMQ = mi.name.toUpperCase().contains("MQ");
        for (int g = 0; g < B; g++) {
            List<Integer> chosen = used.get(g);
            for (int c = 0; c < chosen.size(); c++) {
                List<Integer> pts = new ArrayList<>(points.get(chosen.get(c)));
                pts.sort(Comparator.comparingDouble(i -> xValues[X_NU][i]));
                pts = spread(pts, maxP);
                int base = (g * maxC + c) * maxP;
                for (int p = 0; p < pts.size(); p++) {
                    int i = pts.get(p);
                    x[base + p] = (float) xValues[X_NU][i];
                    y[base + p] = (float) yValues[i];
                    double s = errValues != null ? errValues[i]
                             : Math.max(defaultSigmaAbs, defaultSigmaRel * Math.abs(yValues[i]));
                    sg[base + p] = (float) s;
                    pm[base + p] = 1.0f;
                }
                cm[g * maxC + c] = 1.0f;
                int i0 = pts.get(0);
                for (int f = 0; f < F; f++) {
                    cf[(g * maxC + c) * F + f] = (float) condFeature(condFeatures.get(f), xValues, i0, isMQ);
                }
            }
        }
        Map<String, float[]> in = new LinkedHashMap<>();
        Map<String, long[]> shapes = new LinkedHashMap<>();
        long[] s3 = {B, maxC, maxP};
        in.put("x", x); shapes.put("x", s3);
        in.put("y", y); shapes.put("y", s3);
        in.put("sigma", sg); shapes.put("sigma", s3);
        in.put("point_mask", pm); shapes.put("point_mask", s3);
        in.put("cond_feat", cf); shapes.put("cond_feat", new long[]{B, maxC, F});
        in.put("cond_mask", cm); shapes.put("cond_mask", new long[]{B, maxC});
        Map<String, float[]> out = inference.run(in, shapes);

        String n = mi.name;
        float[] w = out.get(n + "_weights");          // (B,K)
        float[] mean = out.get(n + "_mean");          // (B,K,S)
        float[] chol = out.get(n + "_chol");          // (B,K,S,S)
        float[] pcMean = out.get(n + "_pc_mean");     // (B,K,C,Q)
        float[] pcSd = out.get(n + "_pc_sd");
        int K = nComp, S = mi.shared.size(), Q = mi.perCond.size();

        // ---- rank components per residue
        List<List<Integer>> ranked = new ArrayList<>();
        int nCand = 1;
        for (int g = 0; g < B; g++) {
            Integer[] order = new Integer[K];
            for (int k = 0; k < K; k++) {
                order[k] = k;
            }
            final int gg = g;
            Arrays.sort(order, (a, b) -> Float.compare(w[gg * K + b], w[gg * K + a]));
            List<Integer> keep = new ArrayList<>();
            for (int k : order) {
                if (keep.isEmpty() || w[g * K + k] >= weightCutoff) {
                    keep.add(k);
                }
            }
            ranked.add(keep);
            nCand = Math.max(nCand, keep.size());
        }
        nCand = Math.min(nCand, maxCandidates);

        // ---- assemble candidate parameter vectors
        List<double[]> candidates = new ArrayList<>();
        for (int r = 0; r < nCand; r++) {
            double[] sumWT = new double[nPar], sumW = new double[nPar];
            Transform[] tOf = new Transform[nPar];
            // shared parameters: one contribution per residue that uses the index
            for (int j = 0; j < nTypes; j++) {
                if (sharedIdx[j] < 0) {
                    continue;
                }
                int s = sharedIdx[j];
                for (int g = 0; g < B; g++) {
                    List<Integer> keep = ranked.get(g);
                    int k = keep.get(Math.min(r, keep.size() - 1));
                    double t = mean[(g * K + k) * S + s];
                    double var = 0.0;
                    for (int c2 = 0; c2 < S; c2++) {
                        double l = chol[((g * K + k) * S + s) * S + c2];
                        var += l * l;
                    }
                    Set<Integer> idx = new HashSet<>();
                    for (int e : groups.get(g)) {
                        idx.add(map[e][j]);
                    }
                    for (int p : idx) {
                        double wt = 1.0 / Math.max(var, 1e-12);
                        sumWT[p] += wt * t;
                        sumW[p] += wt;
                        tOf[p] = mi.sharedT.get(s);
                    }
                }
            }
            // per-condition parameters (R2): from the condition slot of each experiment
            for (int j = 0; j < nTypes; j++) {
                if (perCondIdx[j] < 0) {
                    continue;
                }
                int q = perCondIdx[j];
                for (int e = 0; e < nID; e++) {
                    if (points.get(e).isEmpty()) {
                        continue;
                    }
                    int g = groupOf[e];
                    List<Integer> keep = ranked.get(g);
                    int k = keep.get(Math.min(r, keep.size() - 1));
                    int o = ((g * K + k) * maxC + condOf[e]) * Q + q;
                    double t = pcMean[o];
                    double sd = pcSd[o];
                    double wt = 1.0 / Math.max(sd * sd, 1e-12);
                    int p = map[e][j];
                    sumWT[p] += wt * t;
                    sumW[p] += wt;
                    tOf[p] = mi.perCondT.get(q);
                }
            }
            double[] par = new double[nPar];
            for (int p = 0; p < nPar; p++) {
                if (sumW[p] == 0.0) {
                    throw new IllegalStateException("no network estimate for parameter index " + p);
                }
                par[p] = tOf[p].inverse(sumWT[p] / sumW[p]);
            }
            candidates.add(par);
        }
        return candidates;
    }

    // ------------------------------------------------------------------ helpers

    private static double condFeature(String name, double[][] xValues, int i, boolean isMQ) {
        switch (name) {
            case "fieldH": return xValues[X_FIELD_H][i];
            case "fieldX": return xValues[X_FIELD_X][i];
            case "tau": return xValues[X_TAU][i];
            case "exp_SQ": return isMQ ? 0.0 : 1.0;
            case "exp_MQ": return isMQ ? 1.0 : 0.0;
            default: throw new IllegalArgumentException("don't know how to fill condition feature " + name);
        }
    }

    /** At most n items, evenly spread over the list (keeps first and last). */
    private static <T> List<T> spread(List<T> items, int n) {
        if (items.size() <= n) {
            return items;
        }
        List<T> out = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            out.add(items.get((int) Math.round(k * (items.size() - 1) / (double) (n - 1))));
        }
        return out;
    }

    private static int indexOfIgnoreCase(List<String> names, String name) {
        for (int i = 0; i < names.size(); i++) {
            if (names.get(i).equalsIgnoreCase(name)) {
                return i;
            }
        }
        return -1;
    }

    private static int find(int[] parent, int a) {
        while (parent[a] != a) {
            parent[a] = parent[parent[a]];
            a = parent[a];
        }
        return a;
    }

    private static void union(int[] parent, int a, int b) {
        parent[find(parent, a)] = find(parent, b);
    }

    private static class ModelInfo {
        final String name;
        final List<String> shared = new ArrayList<>(), perCond = new ArrayList<>();
        final List<Transform> sharedT = new ArrayList<>(), perCondT = new ArrayList<>();

        ModelInfo(String name) {
            this.name = name;
        }
    }

    /** Inverse of the network's parameter transforms (t-space -> physical value). */
    private static class Transform {
        final String type;
        final double lo, hi, scale;

        Transform(JsonNode p) {
            type = p.get("transform").asText();
            lo = p.path("lo").asDouble(0.0);
            hi = p.path("hi").asDouble(1.0);
            scale = p.path("scale").asDouble(1.0);
        }

        double inverse(double t) {
            switch (type) {
                case "log": return Math.exp(t);
                case "logit": return lo + (hi - lo) / (1.0 + Math.exp(-t));
                case "identity": return t;
                case "asinh": return scale * Math.sinh(t);
                default: throw new IllegalStateException("unknown transform " + type);
            }
        }
    }
}
