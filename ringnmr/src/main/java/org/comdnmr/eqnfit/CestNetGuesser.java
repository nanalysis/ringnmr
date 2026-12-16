package org.comdnmr.eqnfit;

import java.io.File;
import java.io.IOException;
import java.util.*;

/**
 * NetGuesser set up for CEST (and R1rho with its own network).
 * Parameter order: Kex, Pb, deltaA0, deltaB0, R1A, R1B, R2A, R2B (matched by name).
 * xValues rows, as in RING's CEST equations (exact0): 0 offset (ppm), 1 B1 (Hz), 2 Tex (s),
 * 3 field = nucleus frequency (MHz). Offsets are used in ppm directly, the units of deltaA0/deltaB0.
 */
public class CestNetGuesser extends NetGuesser {

    public static final int X_OFFSET = 0, X_B1 = 1, X_TEX = 2, X_FIELD_X = 3;
    private static CestNetGuesser guesser = null;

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

    public static CestNetGuesser getGuesser() throws Exception {
        if (guesser == null) {
            guesser = fromOnnx("/Users/brucejohnson/nmrfx_models/cestnet.onnx");
        }
        return guesser;
    }

    public CestNetGuesser(File sidecarJson, Inference inference) throws IOException {
        super(sidecarJson, inference, cestSettings());
        // R1B is barely determined by these profiles: by default start it from the R1A guess.
        // Call clearCopy("R1B") to use the network's own value (sensible for a network trained with
        // R1B sampled relative to R1A). copyParameter("R2B", "R2A") does the same for R2B.
        copyParameter("R1B", "R1A");
        // intensities are ~0-1, so the CPMG default error (0.1 s^-1) is far too large
        defaultSigmaAbs = 0.01;
        defaultSigmaRel = 0.0;
    }
}
