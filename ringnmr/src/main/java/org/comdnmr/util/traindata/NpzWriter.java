package org.comdnmr.util.traindata;

import java.io.BufferedOutputStream;
import java.io.Closeable;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;

/**
 * Minimal writer for NumPy .npz files (a zip of .npy arrays), no dependencies.
 * Arrays are C-ordered and little-endian; np.load() reads the result directly.
 */
public class NpzWriter implements Closeable {

    private final ZipOutputStream zip;

    public NpzWriter(File file) throws IOException {
        File parent = file.getAbsoluteFile().getParentFile();
        if (parent != null) {
            parent.mkdirs();
        }
        zip = new ZipOutputStream(new BufferedOutputStream(new FileOutputStream(file), 1 << 20));
        zip.setLevel(1);   // fast deflate; padding compresses well
    }

    public void addFloat32(String name, float[] data, int... shape) throws IOException {
        check(name, data.length, shape);
        ByteBuffer b = ByteBuffer.allocate(4 * data.length).order(ByteOrder.LITTLE_ENDIAN);
        b.asFloatBuffer().put(data);
        write(name, "<f4", shape, b.array());
    }

    public void addFloat64(String name, double[] data, int... shape) throws IOException {
        check(name, data.length, shape);
        ByteBuffer b = ByteBuffer.allocate(8 * data.length).order(ByteOrder.LITTLE_ENDIAN);
        b.asDoubleBuffer().put(data);
        write(name, "<f8", shape, b.array());
    }

    public void addInt64(String name, long[] data, int... shape) throws IOException {
        check(name, data.length, shape);
        ByteBuffer b = ByteBuffer.allocate(8 * data.length).order(ByteOrder.LITTLE_ENDIAN);
        b.asLongBuffer().put(data);
        write(name, "<i8", shape, b.array());
    }

    public void addBool(String name, boolean[] data, int... shape) throws IOException {
        check(name, data.length, shape);
        byte[] bytes = new byte[data.length];
        for (int i = 0; i < data.length; i++) {
            bytes[i] = (byte) (data[i] ? 1 : 0);
        }
        write(name, "|b1", shape, bytes);
    }

    private static void check(String name, int length, int[] shape) {
        long n = 1;
        for (int s : shape) {
            n *= s;
        }
        if (n != length) {
            throw new IllegalArgumentException(
                String.format("%s: data length %d does not match shape product %d", name, length, n));
        }
    }

    private void write(String name, String descr, int[] shape, byte[] body) throws IOException {
        StringBuilder shp = new StringBuilder("(");
        for (int i = 0; i < shape.length; i++) {
            shp.append(shape[i]);
            if (shape.length == 1 || i < shape.length - 1) {
                shp.append(", ");
            }
        }
        shp.append(")");
        String dict = "{'descr': '" + descr + "', 'fortran_order': False, 'shape': " + shp + ", }";
        // magic(6) + version(2) + header-length(2) + header, padded with spaces to a multiple of 64, ending in \n
        int unpadded = 10 + dict.length() + 1;
        int pad = (64 - unpadded % 64) % 64;
        StringBuilder header = new StringBuilder(dict);
        for (int i = 0; i < pad; i++) {
            header.append(' ');
        }
        header.append('\n');
        byte[] hb = header.toString().getBytes(StandardCharsets.US_ASCII);

        zip.putNextEntry(new ZipEntry(name + ".npy"));
        zip.write(new byte[]{(byte) 0x93, 'N', 'U', 'M', 'P', 'Y', 1, 0});
        zip.write(new byte[]{(byte) (hb.length & 0xff), (byte) ((hb.length >> 8) & 0xff)});
        zip.write(hb);
        zip.write(body);
        zip.closeEntry();
    }

    @Override
    public void close() throws IOException {
        zip.close();
    }
}
