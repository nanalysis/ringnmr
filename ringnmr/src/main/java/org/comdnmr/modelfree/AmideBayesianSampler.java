package org.comdnmr.modelfree;

import org.apache.commons.rng.sampling.distribution.DirichletSampler;

/**
 * Bayesian bootstrap sampler that applies the same segmented weighting strategy as
 * {@link AmideNonparametricSampler}, but draws continuous weights from independent
 * Dirichlet distributions rather than discrete selection counts.
 *
 * <p>For the three canonical amide spectral-density frequency classes — J(0), J(ω_N),
 * J(0.87ω_H) — a separate Dirichlet(1, …, 1) sampler of dimension {@code nFields} is
 * used. Each draw is scaled so that the weights for a given frequency class sum to
 * {@code nFields}, matching the scale of the integer counts produced by
 * {@link AmideNonparametricSampler}.
 *
 * <p>Because the Dirichlet distribution is continuous, this sampler can be called an
 * unlimited number of times, unlike {@link AmideNonparametricSampler}.
 */
public class AmideBayesianSampler extends WeightSampler<R1R2NOEDataValue> {

    private static final int N_FREQ_CLASSES = 3;

    private final DirichletSampler[] dirichlets;

    /**
     * Constructs an {@code AmideBayesianSampler} for the given relaxation data.
     *
     * @param data the relaxation data to be resampled
     */
    public AmideBayesianSampler(MolDataValues<R1R2NOEDataValue> data) { this(data, false); }

    // Added for use in the regularization paper; not used within RING.
    public static AmideBayesianSampler withFixedSeed(MolDataValues<R1R2NOEDataValue> data) {
        return new AmideBayesianSampler(data, true);
    }

    private AmideBayesianSampler(MolDataValues<R1R2NOEDataValue> data, boolean seed) {
        super(data, seed);
        dirichlets = new DirichletSampler[N_FREQ_CLASSES];
        double alpha = matchedAlpha(getNFields());
        for (int i = 0; i < N_FREQ_CLASSES; i++) {
            dirichlets[i] = DirichletSampler.symmetric(rng, getNFields(), alpha);
        }
    }


    /**
     * Returns the Dirichlet concentration that makes this sampler's weight
     * covariance match that of the multinomial field-selection bootstrap in
     * {@link AmideNonparametricSampler}.
     *
     * <p>For a symmetric Dirichlet of dimension {@code n} scaled to unit mean, the
     * weight covariance is {@code (n / (n*alpha + 1)) * (delta_jm - 1/n)}; multinomial
     * counts give {@code (delta_jm - 1/n)}. The infinitesimal-jackknife variance in
     * {@link FitSpec#computeStatistics(double[][], double[][])} is <em>quadratic</em>
     * in that covariance, so {@code alpha = 1} understates the error by
     * {@code (n*alpha + 1) / n} - a factor of 4/3 at the usual three fields.
     * {@code alpha = (n - 1)/n} drives that factor to unity.
     *
     * @param nFields the Dirichlet dimension, i.e. the number of static fields
     * @return the matching concentration parameter
     */
    static double matchedAlpha(int nFields) {
        // A one-dimensional Dirichlet is a constant, so the concentration is moot.
        return nFields < 2 ? 1.0 : (nFields - 1.0) / nFields;
    }

    /**
     * Returns the next bootstrap replicate, branching on the data's
     * {@link R1R2NOEMolDataValues.J0Mode}.
     *
     * <p>For {@link R1R2NOEMolDataValues.J0Mode#INDEPENDENT} the copy carries a
     * 3F weight vector (Dirichlet draws scaled by F per frequency class).
     *
     * <p>For {@link R1R2NOEMolDataValues.J0Mode#AVERAGED_JACKKNIFE} the copy
     * carries per-field Γ regression weights (via
     * {@link R1R2NOEMolDataValues#setJ0Weights}) and a (1 + 2F) chi-sq weight
     * vector with 1.0 at index 0 for the single J(0).
     *
     * @return a new {@link MolDataValues} representing the current bootstrap replicate
     */
    @Override
    public MolDataValues<R1R2NOEDataValue> sample() {
        int nFields = getNFields();
        double[] d0 = dirichlets[0].sample();
        double[] d1 = dirichlets[1].sample();
        double[] d2 = dirichlets[2].sample();

        R1R2NOEMolDataValues copy = (R1R2NOEMolDataValues) data.copy();

        if (((R1R2NOEMolDataValues) data).getJ0Mode() == R1R2NOEMolDataValues.J0Mode.AVERAGED_JACKKNIFE) {
            double[] j0Weights = new double[nFields];
            for (int k = 0; k < nFields; k++) j0Weights[k] = d0[k] * nFields;
            copy.setJ0Weights(j0Weights);

            double[] chiSqWeights = new double[1 + 2 * nFields];
            chiSqWeights[0] = 1.0;
            for (int k = 0; k < nFields; k++) {
                chiSqWeights[1 + k * 2]     = d1[k] * nFields;
                chiSqWeights[1 + k * 2 + 1] = d2[k] * nFields;
            }
            copy.setWeights(chiSqWeights);
        } else {
            double[] weights = new double[3 * nFields];
            for (int k = 0; k < nFields; k++) {
                weights[k * 3]     = d0[k] * nFields;
                weights[k * 3 + 1] = d1[k] * nFields;
                weights[k * 3 + 2] = d2[k] * nFields;
            }
            copy.setWeights(weights);
        }
        return copy;
    }
}
