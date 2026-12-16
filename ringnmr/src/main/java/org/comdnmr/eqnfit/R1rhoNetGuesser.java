package org.comdnmr.eqnfit;

import java.io.File;
import java.io.IOException;
import java.util.*;

/**
 * NetGuesser set up for two-state off-resonance R1rho (R1rho in 1/s vs offset).
 * Parameter order: Kex, Pb, deltaA0, deltaB0, R1A, R1B, R2A, R2B (matched by name).
 * xValues rows, as in RING's R1rho equations (EXACT0): 0 offset (ppm), 1 B1 spin-lock field (Hz),
 * 2 delay (s), 3 field = nucleus frequency (MHz). Offsets are used in ppm directly.
 */
public class R1rhoNetGuesser extends NetGuesser {

    public static final int X_OFFSET = 0, X_B1 = 1, X_DELAY = 2, X_FIELD_X = 3;
    private static R1rhoNetGuesser guesser = null;

    public static Settings r1rhoSettings() {
        Settings s = new Settings();
        s.xRow = X_OFFSET;
        s.featureRows.put("B1", X_B1);
        s.featureRows.put("delay", X_DELAY);
        s.featureRows.put("fieldX", X_FIELD_X);
        s.globalParams.addAll(List.of("kex", "pb"));
        s.conditionOrderRow = X_B1;
        return s;
    }

    public static R1rhoNetGuesser fromOnnx(String onnxPath) throws Exception {
        return new R1rhoNetGuesser(sidecarFor(onnxPath), new OnnxInference(onnxPath));
    }

    public static R1rhoNetGuesser getGuesser() throws Exception {
        if (guesser == null) {
            guesser = fromOnnx("/Users/brucejohnson/nmrfx_models/r1rhonet.onnx");
        }
        return guesser;
    }

    public R1rhoNetGuesser(File sidecarJson, Inference inference) throws IOException {
        super(sidecarJson, inference, r1rhoSettings());
        // R1B is barely determined by these profiles: by default start it from the R1A guess.
        // Call clearCopy("R1B") to use the network's own value (sensible for a network trained with
        // R1B sampled relative to R1A). copyParameter("R2B", "R2A") does the same for R2B.
        copyParameter("R1B", "R1A");
        // used only when errValues is null: R1rho errors are typically a few percent, >= 0.2 1/s
        defaultSigmaAbs = 0.2;
        defaultSigmaRel = 0.03;
    }
}
