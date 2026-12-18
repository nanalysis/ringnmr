package org.comdnmr.util.traindata;

import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.io.Writer;
import java.util.Arrays;
import java.util.List;

/**
 * Accumulates training samples and writes them as .npz shards in the format
 * read by cpmgnet/data.py:
 *
 *   x, y, sigma, point_mask        (N, C, P)
 *   cond_feat                      (N, C, F)
 *   cond_mask                      (N, C)
 *   gen_model                      (N,)
 *   <model>__shared                (N, S)
 *   <model>__percond               (N, C, Q)
 *   <model>__has                   (N,)
 *
 * Arrays are padded to maxConditions x maxPoints; masks mark real entries.
 * Shards are named <prefix>_00000.npz, <prefix>_00001.npz, ...
 */
public class NpzShardBuilder {

    private final File outDir;
    private final String prefix;
    private final int capacity, maxC, maxP, nF, nS, nQ;
    private final String modelName;
    private final long genModelIndex;

    private float[] x, y, sigma, condFeat;
    private boolean[] pointMask, condMask;
    private double[] shared, percond;
    private int count = 0;
    private int shardIndex = 0;
    private long totalWritten = 0;

    public NpzShardBuilder(File outDir, String prefix, int samplesPerShard, int maxConditions, int maxPoints,
                           int nCondFeatures, String modelName, int genModelIndex, int nShared, int nPerCond) {
        this.outDir = outDir;
        this.prefix = prefix;
        this.capacity = samplesPerShard;
        this.maxC = maxConditions;
        this.maxP = maxPoints;
        this.nF = nCondFeatures;
        this.modelName = modelName;
        this.genModelIndex = genModelIndex;
        this.nS = nShared;
        this.nQ = nPerCond;
        allocate();
    }

    private void allocate() {
        int cp = capacity * maxC * maxP;
        x = new float[cp];
        Arrays.fill(x, 1.0f);           // padded x must be > 0 (network takes log)
        y = new float[cp];
        sigma = new float[cp];
        Arrays.fill(sigma, 1.0f);
        pointMask = new boolean[cp];
        condFeat = new float[capacity * maxC * nF];
        condMask = new boolean[capacity * maxC];
        shared = new double[capacity * nS];
        percond = new double[capacity * maxC * nQ];
        Arrays.fill(percond, 1.0);      // padded conditions: any finite positive value
        count = 0;
    }

    /**
     * Add one sample.
     *
     * @param xs        x values per condition (may differ between conditions)
     * @param ys        noisy y values per condition
     * @param sigmas    per-point uncertainties per condition
     * @param condFeats condition features [condition][feature], in manifest order
     * @param sharedPar shared (global) parameters, physical units
     * @param perCond   per-condition parameters [condition][q], physical units
     */
    public void add(List<List<Double>> xs, List<List<Double>> ys, List<List<Double>> sigmas,
                    double[][] condFeats, double[] sharedPar, double[][] perCond) {
        int nc = ys.size();
        if (nc > maxC) {
            throw new IllegalArgumentException("sample has " + nc + " conditions; max_conditions is " + maxC);
        }
        if (sharedPar.length != nS) {
            throw new IllegalArgumentException("expected " + nS + " shared parameters, got " + sharedPar.length);
        }
        for (int c = 0; c < nc; c++) {
            List<Double> xc = xs.get(c), yc = ys.get(c), sc = sigmas.get(c);
            int np = yc.size();
            if (np > maxP) {
                throw new IllegalArgumentException("condition has " + np + " points; max_points is " + maxP);
            }
            int base = (count * maxC + c) * maxP;
            for (int p = 0; p < np; p++) {
                x[base + p] = xc.get(p).floatValue();
                y[base + p] = yc.get(p).floatValue();
                sigma[base + p] = sc.get(p).floatValue();
                pointMask[base + p] = true;
            }
            condMask[count * maxC + c] = true;
            for (int f = 0; f < nF; f++) {
                condFeat[(count * maxC + c) * nF + f] = (float) condFeats[c][f];
            }
            for (int q = 0; q < nQ; q++) {
                percond[(count * maxC + c) * nQ + q] = perCond[c][q];
            }
        }
        System.arraycopy(sharedPar, 0, shared, count * nS, nS);
        count++;
        if (count == capacity) {
            flush();
        }
    }

    /** Write any buffered samples as a (possibly short) shard. */
    public void flush() {
        if (count == 0) {
            return;
        }
        int n = count;
        File file = new File(outDir, String.format("%s_%05d.npz", prefix, shardIndex));
        try (NpzWriter w = new NpzWriter(file)) {
            w.addFloat32("x", Arrays.copyOf(x, n * maxC * maxP), n, maxC, maxP);
            w.addFloat32("y", Arrays.copyOf(y, n * maxC * maxP), n, maxC, maxP);
            w.addFloat32("sigma", Arrays.copyOf(sigma, n * maxC * maxP), n, maxC, maxP);
            w.addBool("point_mask", Arrays.copyOf(pointMask, n * maxC * maxP), n, maxC, maxP);
            w.addFloat32("cond_feat", Arrays.copyOf(condFeat, n * maxC * nF), n, maxC, nF);
            w.addBool("cond_mask", Arrays.copyOf(condMask, n * maxC), n, maxC);
            long[] gen = new long[n];
            Arrays.fill(gen, genModelIndex);
            w.addInt64("gen_model", gen, n);
            w.addFloat64(modelName + "__shared", Arrays.copyOf(shared, n * nS), n, nS);
            w.addFloat64(modelName + "__percond", Arrays.copyOf(percond, n * maxC * nQ), n, maxC, nQ);
            boolean[] has = new boolean[n];
            Arrays.fill(has, true);
            w.addBool(modelName + "__has", has, n);
        } catch (IOException e) {
            throw new UncheckedIOException(e);
        }
        totalWritten += n;
        System.out.println(String.format("[npz] wrote %s (%d samples, %d total)", file.getPath(), n, totalWritten));
        shardIndex++;
        allocate();
    }

    /** Write <prefix>_manifest.json describing names and order, for checking against the network spec. */
    public void writeManifest(List<String> condFeatures, List<String> sharedNames, List<String> perCondNames,
                              List<String> generatingModels) {
        outDir.mkdirs();
        File file = new File(outDir, prefix + "_manifest.json");
        try (Writer w = new FileWriter(file)) {
            w.write("{\n");
            w.write("  \"model\": " + q(modelName) + ",\n");
            w.write("  \"gen_model_index\": " + genModelIndex + ",\n");
            w.write("  \"max_conditions\": " + maxC + ",\n");
            w.write("  \"max_points\": " + maxP + ",\n");
            w.write("  \"cond_features\": " + list(condFeatures) + ",\n");
            w.write("  \"shared\": " + list(sharedNames) + ",\n");
            w.write("  \"per_condition\": " + list(perCondNames) + ",\n");
            w.write("  \"generating_models\": " + list(generatingModels) + "\n");
            w.write("}\n");
        } catch (IOException e) {
            throw new UncheckedIOException(e);
        }
    }

    private static String q(String s) {
        return "\"" + s.replace("\\", "\\\\").replace("\"", "\\\"") + "\"";
    }

    private static String list(List<String> items) {
        StringBuilder b = new StringBuilder("[");
        for (int i = 0; i < items.size(); i++) {
            b.append(q(items.get(i)));
            if (i < items.size() - 1) {
                b.append(", ");
            }
        }
        return b.append("]").toString();
    }
}
