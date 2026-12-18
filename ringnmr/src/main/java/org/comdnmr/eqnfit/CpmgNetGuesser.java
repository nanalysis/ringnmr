package org.comdnmr.eqnfit;

import java.io.File;
import java.io.IOException;
import java.util.*;

/**
 * NetGuesser set up for CPMG (FAST, SLOW, MQ).
 * xValues rows: 0 nu_CPMG, 1 fieldX, 2 fieldH, 3 tau. Change the X_* constants if yours differ.
 */
public class CpmgNetGuesser extends NetGuesser {

    private static CpmgNetGuesser guesser = null;
    /** Rows of xValues. */
    public static final int X_NU = 0, X_FIELD_X = 1, X_FIELD_H = 2, X_TAU = 3;

    public static Settings cpmgSettings() {
        Settings s = new Settings();
        s.xRow = X_NU;
        s.featureRows.put("fieldX", X_FIELD_X);
        s.featureRows.put("fieldH", X_FIELD_H);
        s.featureRows.put("tau", X_TAU);
        s.fixedFeatures.put("CPMGFAST", Map.of("exp_SQ", 1.0, "exp_MQ", 0.0));
        s.fixedFeatures.put("CPMGSLOW", Map.of("exp_SQ", 1.0, "exp_MQ", 0.0));
        s.fixedFeatures.put("CPMGMQ", Map.of("exp_SQ", 0.0, "exp_MQ", 1.0));
        s.globalParams.addAll(List.of("kex", "pa"));
        s.conditionOrderRow = X_FIELD_H;
        return s;
    }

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
        super(sidecarJson, inference, cpmgSettings());
    }
}
