package org.comdnmr.eqnfit;

import ai.onnxruntime.OnnxTensor;
import ai.onnxruntime.OnnxValue;
import ai.onnxruntime.OrtEnvironment;
import ai.onnxruntime.OrtSession;

import java.nio.FloatBuffer;
import java.util.HashMap;
import java.util.Map;

/** CpmgNetGuesser.Inference backed by ONNX Runtime (com.microsoft.onnxruntime:onnxruntime). */
public class OnnxInference implements CpmgNetGuesser.Inference {

    private final OrtEnvironment env;
    private final OrtSession session;

    public OnnxInference(String onnxPath) throws Exception {
        env = OrtEnvironment.getEnvironment();
        session = env.createSession(onnxPath, new OrtSession.SessionOptions());
    }

    @Override
    public Map<String, float[]> run(Map<String, float[]> inputs, Map<String, long[]> shapes) throws Exception {
        Map<String, OnnxTensor> tensors = new HashMap<>();
        try {
            for (Map.Entry<String, float[]> e : inputs.entrySet()) {
                tensors.put(e.getKey(),
                    OnnxTensor.createTensor(env, FloatBuffer.wrap(e.getValue()), shapes.get(e.getKey())));
            }
            Map<String, float[]> out = new HashMap<>();
            try (OrtSession.Result result = session.run(tensors)) {
                for (Map.Entry<String, OnnxValue> e : result) {
                    FloatBuffer fb = ((OnnxTensor) e.getValue()).getFloatBuffer();
                    float[] a = new float[fb.remaining()];
                    fb.get(a);
                    out.put(e.getKey(), a);
                }
            }
            return out;
        } finally {
            for (OnnxTensor t : tensors.values()) {
                t.close();
            }
        }
    }

    @Override
    public void close() throws Exception {
        session.close();
    }
}
