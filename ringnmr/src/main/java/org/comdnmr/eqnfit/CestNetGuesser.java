package org.comdnmr.eqnfit;

import java.io.File;
import java.io.IOException;
import java.util.*;

/**
 * NetGuesser set up for CEST (and R1rho with its own network).
 * Parameter order: Kex, Pb, deltaA0, deltaB0, R1A, R1B, R2A, R2B (matched by name).
 * Assumed xValues rows: 0 offset (Hz), 1 B1 (Hz), 2 Tex (s), 3 fieldX (MHz).
 * CHECK these against your CEST fitter and change the X_* constants if they differ;
 * the units must match the training data (the network converts offsets to ppm with fieldX).
 */
public class CestNetGuesser extends NetGuesser {

    public static final int X_OFFSET = 0, X_B1 = 1, X_TEX = 2, X_FIELD_X = 3;

    public static Settings cestSettings() {
        Settings s = new Settings();
        s.xRow = X_OFFSET;
        s.featureRows.put("B1", X_B1);
        s.featureRows.put("Tex", X_TEX);
        s.featureRows.put("fieldX", X_FIELD_X);
        s.globalParams.addAll(List.of("kex", "pb"));
        s.conditionOrderRow = X_B1;
        return s;
    }

    public static CestNetGuesser fromOnnx(String onnxPath) throws Exception {
        return new CestNetGuesser(sidecarFor(onnxPath), new OnnxInference(onnxPath));
    }

    public CestNetGuesser(File sidecarJson, Inference inference) throws IOException {
        super(sidecarJson, inference, cestSettings());
        // intensities are ~0-1, so the CPMG default error (0.1 s^-1) is far too large
        defaultSigmaAbs = 0.01;
        defaultSigmaRel = 0.0;
    }
}
