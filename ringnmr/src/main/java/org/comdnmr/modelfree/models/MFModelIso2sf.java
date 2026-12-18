/*
 * CoMD/NMR Software : A Program for Analyzing NMR Dynamics Data
 * Copyright (C) 2018-2019 Bruce A Johnson
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */
/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package org.comdnmr.modelfree.models;

import org.comdnmr.modelfree.FitSpec;

import java.util.List;

/**
 *
 * @author brucejohnson
 * @author simonhulse
 */
public class MFModelIso2sf extends MFModelIso2s {
    private static final double CRLB_CAP_TAU = 10.0;   // ~tau_m in ns: no information
    private static final double CRLB_CAP_S2 = 1.0;    // full range of 1 - S2
    private static final double CRLB_FLOOR = 1.0e-9; // numerical guard only
    public static final double TAU_PRIME = 30.0e-3;
    /** Knee of the log-sum penalty on term weights.  Weights are shares of J in
     *  [0,1]; measured spurious components sit at median 0.14 and genuine ones
     *  at 0.59, so 0.05-0.10 places the knee between them. */
    private static final double W_PRIME = 0.08;

    public static volatile double PIN_FRACTION = 0.05;
    private static final double ORDER_WEIGHT = 5000.0;  // stiff: labelling
    private static final double CEILING_WEIGHT = 250.0;  // soft: physical prior
    private static final double CEILING_ONSET = 0.4;  // fraction of tau_m

    //            return getParValues(tauLower(), 0.0, 0.001, 0.0, TAU_PRIME);
    public enum ORDERPARS {
        TAUM(4) {
            @Override
            public void setParam(MFModelIso2sf model, double value) {
                model.tauM = value;
            }

            @Override
            public double getParam(MFModelIso2sf model) {
                return model.tauM;
            }

            @Override
            public double getLowerBound(MFModelIso2sf model) {
                return 0.0;
            }
        },
        SF2(0) {
            @Override
            public void setParam(MFModelIso2sf model, double value) {
                model.sf2 = value;
            }

            @Override
            public double getParam(MFModelIso2sf model) {
                return model.sf2;
            }

            @Override
            public double getLowerBound(MFModelIso2sf model) {
                return 0.0;
            }

        },
        TAUF(1) {
            @Override
            public void setParam(MFModelIso2sf model, double value) {
                model.tauF = value;
            }

            @Override
            public double getParam(MFModelIso2sf model) {
                return model.tauF;
            }

            @Override
            public double getLowerBound(MFModelIso2sf model) {
                return 0.0;
            }

        },
        SS2(2) {
            @Override
            public void setParam(MFModelIso2sf model, double value) {
                model.ss2 = value;
            }

            @Override
            public double getParam(MFModelIso2sf model) {
                return model.ss2;
            }

            @Override
            public double getLowerBound(MFModelIso2sf model) {
                return 0.0;
            }

        },
        TAUS(3) {
            @Override
            public void setParam(MFModelIso2sf model, double value) {
                model.tauS = value;
            }

            @Override
            public double getParam(MFModelIso2sf model) {
                return model.tauS;
            }

            /** Floor at slowLimit() so the slow box is [slowLimit(), targetTau/2],
             *  the same box MFModelIso1s uses.  Together with the tau_f ceiling
             *  in getUpper() this makes the two channels disjoint, which breaks
             *  the (sf2,tauF) <-> (ss2,tauS) exchange symmetry by construction
             *  rather than leaving it to canonicalise()/normalizeChannels().
             *  A thresholded slow mode is still pinned to zero: ThresholdedPars
             *  .threshold() rewrites this bound to 0 after getLower() builds it. */
            @Override
            public double getLowerBound(MFModelIso2sf model) {
                return model.slowLimit();
            }
        };

        final int index;

        ORDERPARS(int index) {
            this.index = index;
        }

        public int index() {
            return index;
        }

        public abstract void setParam(MFModelIso2sf model, double value);

        public abstract double getParam(MFModelIso2sf model);

        public abstract double getLowerBound(MFModelIso2sf model);
    }

    double tauF;
    double complexityS2F = 0.0;
    double complexityS2S = 0.0;
    double complexityTauF = 0.0;
    double complexityTauS = 0.0;
    double[] crlb = null;
    /**
     * What the regularization penalty acts on.
     *
     * <p>{@code PARAMETER} is the original scheme: |1 - S2f|, |1 - S2s| and a
     * log-sum on each tau.  {@code TERM} penalises each internal term's share
     * of J instead, which is dimensionless and independent of how large the
     * parameter happens to be.  Both are kept selectable so the two can be
     * compared under an identical binary -- otherwise any difference conflates
     * the formulation with the optimizer fixes.</p>
     */

    private FitSpec.ComplexityMode complexityMode = FitSpec.ComplexityMode.TERMS;

    public void setComplexityMode(FitSpec.ComplexityMode mode) {
        this.complexityMode = mode;
    }

    public FitSpec.ComplexityMode getComplexityMode() {
        return complexityMode;
    }

    // ---- linearisation weights: frozen per pass, never touched during a fit ----
    // TERM mode
    private double wTerm2 = 1.0 / (Math.log(10.0) * W_PRIME);   // = c'(0)
    private double wTerm3 = 1.0 / (Math.log(10.0) * W_PRIME);
    private double wTerm4 = 1.0 / (Math.log(10.0) * W_PRIME);
    // raw term weights from the most recent calc(), read by updateTermWeights()
    private double w2Last = 0.0, w3Last = 0.0, w4Last = 0.0;
    // PARAMETER mode
    private double wTauF = 1.0 / (Math.log(10.0) * TAU_PRIME);
    private double wTauS = 1.0 / (Math.log(10.0) * TAU_PRIME);
    private ThresholdedPars thresholdedPars = null;

    public double getWTauF() {
        return wTauF;
    }

    public double getWTauS() {
        return wTauS;
    }

    public double getWTerm2() {
        return wTerm2;
    }
    public double getWTerm3() {
        return wTerm3;
    }
    public double getWTerm4() {
        return wTerm4;
    }
    public MFModelIso2sf(boolean fitTau, double targetTau, double tauFraction,
                         boolean includeEx) {
        super(fitTau, targetTau, tauFraction, includeEx);
        nPars = includeEx ? 5 : 4;
    }

    public MFModelIso2sf(double targetTau) {
        this(false, targetTau, 0.0, false);
    }

    public MFModelIso2sf() {
        this(true, 0.0, 0.0, false);
    }

    @Override
    public List<String> getParNames() {
        return getAllParNames("Sf2", "Tau_f", "Ss2", "Tau_s");
    }

    public double getTauF() {
        return tauF;
    }

    public double getTauS() {
        return tauS;
    }

    public double getSs2() {
        return ss2;
    }

    public double getSf2() {
        return sf2;
    }

    public double getSN() {
        return sN;
    }

    @Override
    public double[] calc(double[] omegas) {
        double tauM = 1.0e-9 * this.tauM;
        double tauF = 1.0e-9 * this.tauF;
        double tauS = 1.0e-9 * this.tauS;
        double ss2 = this.ss2;
        double sf2 = this.sf2;

        // Collapse a slow channel that carries no amplitude BEFORE the products
        // below are cached.  tauPrime, tauMPlusTauS and the tauS products are all
        // functions of tauS, so collapsing afterwards leaves them holding values
        // for a tauS that is no longer in force.  Today that is invisible only
        // because the zeroed amplitudes multiply those stale denominators to zero
        // in both term2 and term4; reorder the block or reuse tauPrime elsewhere
        // and it becomes a real bug.
        if ((sf2 / sN) * (1.0 - ss2) < 1.0e-4) {
            tauS = 0.0;
            ss2 = 1.0;
        }

        // TODO: Exactly the same as 1sf. Should think about DRY
        double tauMTimesPt4 = 0.4 * tauM;
        double tauM2 = tauM * tauM;
        double tauF2 = tauF * tauF;
        double tauS2 = tauS * tauS;
        double tauMPlusTauF = tauM + tauF;
        double tauMPlusTauF2 = tauMPlusTauF * tauMPlusTauF;
        double tauMPlusTauS = tauM + tauS;
        double tauMPlusTauS2 = tauMPlusTauS * tauMPlusTauS;
        double tauFTimesTauS = tauF * tauS;
        double tauPrime = tauF * (tauM + tauS) + tauM * tauS;
        double tauPrime2 = tauPrime * tauPrime;
        double tauM2TimesTauF2 = tauM2 * tauF2;
        double tauM2TimesTauS2 = tauM2 * tauS2;
        double tauM2TimesTauF2TimesTauS2 = tauM2 * tauF2 * tauS2;
        double[] js = new double[omegas.length];
        int index = 0;
        double w2 = 0.0, w3 = 0.0, w4 = 0.0;
        for (double omega : omegas) {
            double omega2 = omega * omega;
            double term1 = ((sf2 / sN) * ss2) / (1.0 + omega2 * tauM2);
            double term2 = (sf2 / sN) * (1.0 - ss2) * (
                    (tauS * tauMPlusTauS) / (omega2 * tauM2TimesTauS2 + tauMPlusTauS2)
            );
            double term3 = (1.0 - (sf2 / sN)) * ss2 * (
                    (tauF * tauMPlusTauF) / (omega2 * tauM2TimesTauF2 + tauMPlusTauF2)
            );
            // guard against division by zero error when tauf and taus are zero
            double term4 = 0.0;
            if (!(tauF < 1.0e-15 && tauS < 1.0e-15)) {
                term4 = (1.0 - (sf2 / sN)) * (1.0 - ss2) * (
                        (tauFTimesTauS * tauPrime) / (omega2 * tauM2TimesTauF2TimesTauS2 + tauPrime2)
                );
            }
            double tot = term1 + term2 + term3 + term4;   // NEW
            if (tot > 0.0) {                              // NEW
                w2 = Math.max(w2, term2 / tot);           // NEW
                w3 = Math.max(w3, term3 / tot);           // NEW
                w4 = Math.max(w4, term4 / tot);           // NEW
            }
            js[index++] = tauMTimesPt4 * (term1 + term2 + term3 + term4);
        }
        w2Last = w2;
        w3Last = w3;
        w4Last = w4;
        if (complexityMode != FitSpec.ComplexityMode.PARAMETER) {
            complexityS2S = wTerm2 * w2;    // slow term
            complexityS2F = wTerm3 * w3;    // fast term
            complexityTauF = wTerm4 * w4;   // cross term
            complexityTauS =
                    (complexityMode == FitSpec.ComplexityMode.HYBRID && this.tauM > 0.0)
                            ? (this.tauF + this.tauS) / this.tauM
                            : 0.0;
        } else {
            // Original parameter-space scheme.  Uses this.sf2/this.ss2 etc, the
            // model fields, NOT the locals above -- those were converted to
            // seconds and may have been zeroed by the small-amplitude guard.
            complexityS2F = Math.abs(1.0 - this.sf2);
            complexityS2S = Math.abs(1.0 - this.ss2);
            complexityTauF = wTauF * this.tauF;
            complexityTauS = wTauS * this.tauS;
        }
        return js;
    }

    public void updateCRLB(double[] crlb) {
        if (crlb == null) {                 // cramerRao rejected it (cond too high,
            return;                         // or Cholesky failed) - keep previous
        }
        double s2 = (sf2 / sN) * ss2;       // note sN: matters for methyl
        if (s2 < 0.05 || tauS > 0.4 * tauM) {
            return;                         // degenerate corner; previous weights safer
        }
        if (this.crlb == null) {
            this.crlb = crlb.clone();
            return;
        }
        // Infinity means "this parameter is not in the model at this point" -
        // legitimate, and not a reason to discard the whole array. Take the finite
        // entries; carry the previous value forward for the rest.
        for (int i = 0; i < crlb.length; i++) {
            double c = crlb[i];
            if (c > 0.0 && !Double.isInfinite(c) && !Double.isNaN(c)) {
                this.crlb[i] = c;
            }
        }
    }

    /**
     * Refresh the linearisation weights from the term weights of the last fit.
     * MM surrogate for log10(1 + w/W_PRIME): c'(w) = 1/(ln10 * (w + W_PRIME)).
     * Call ONCE between passes, after canonicalise() and before the next fit.
     * Never call it from inside the objective function -- it must read the
     * PREVIOUS iterate, or the penalty stops being log-sum and the MM
     * convergence argument is lost.
     */
    public void updateTermWeights() {
        if (complexityMode != FitSpec.ComplexityMode.PARAMETER) {
            wTerm2 = 1.0 / (Math.log(10.0) * (w2Last + W_PRIME));
            wTerm3 = 1.0 / (Math.log(10.0) * (w3Last + W_PRIME));
            wTerm4 = 1.0 / (Math.log(10.0) * (w4Last + W_PRIME));
        } else {
            // PARAMETER mode reads tauF/tauS, which pars() does set -- so it
            // needs no preceding calc(), unlike the TERM branch.
            wTauF = 1.0 / (Math.log(10.0) * (tauF + TAU_PRIME));
            wTauS = 1.0 / (Math.log(10.0) * (tauS + TAU_PRIME));
        }
    }

    /**
     * 1/CRLB, guarded. Zero means "this parameter contributes no penalty".
     */
// caps are in each parameter's own units, so they can't be one constant
    private static double invCrlb(double c, double cap) {
        return 1.0;
//        if (Double.isNaN(c)) {
//            return 1.0 / cap;                 // fail toward the simple model
//        }
//        return 1.0 / Math.min(Math.max(c, CRLB_FLOOR), cap);
    }

    /** The un-linearised log-sum penalty the MM surrogate approximates, for the
     *  fast term.  Reporting only; the objective uses the surrogate. */
    public double trueComplexityTermFast() {
        return Math.log10((w3Last + W_PRIME) / W_PRIME);
    }

    @Override
    public double[] calc(double[] omegas, double[] pars) {
        pars(pars);
        return calc(omegas);
    }

    @Override
    public void pars(double[] pars) {
        int parStart = 0;
        if (fitTau) {
            tauM = pars[0];
            parStart = 1;
        }

        this.sf2 = pars[parStart];
        this.tauF = pars[parStart + 1];
        this.ss2 = pars[parStart + 2];
        this.tauS = pars[parStart + 3];
    }

    @Override
    public double[] canonicalizePars(double[] currentPars) {
        pars(currentPars);
        return createStandardPars(sf2, tauF, ss2, tauS);

    }

    public double[] getPars() {
        double[] pars;
        int start;
        if (fitTau) {
            pars = new double[5];
            pars[0] = tauM;
            start = 1;
        } else {
            pars = new double[4];
            start = 0;
        }
        pars[start] = sf2;
        pars[start + 1] = tauF;
        pars[start + 2] = ss2;
        pars[start + 3] = tauS;

        return pars;

    }

    @Override
    public double[] getStandardPars(double[] pars) {

        pars(pars);
        double[] newPars = createStandardPars(sf2, tauF, ss2, tauS);
        pars(newPars);
        return newPars;
    }

    @Override
    public double getComplexityS2F() {
        return complexityS2F;
    }

    @Override
    public double getComplexityS2S() {
        return complexityS2S;
    }

    @Override
    public double getComplexityTauF() {
        return complexityTauF;
    }

    @Override
    public double getComplexityTauS() {
        return complexityTauS;
    }

    public double[] calc(double[] omegas, double sf2, double tauF, double ss2, double tauS) {
        this.sf2 = sf2;
        this.tauF = tauF;
        this.ss2 = ss2;
        this.tauS = tauS;
        return calc(omegas);
    }


    /**
     * Smooth constraint penalties: tau ceilings and the fast/slow ordering.
     * Each violation is expressed as a fraction of the tau range, so the three
     * terms are commensurate and one constant scales all of them.
     */
    public double constraintPenalty() {
        double p = 0.0;
        double onset = CEILING_ONSET * tauM;
        for (double tau : new double[]{tauF, tauS}) {
            double over = tau - onset;
            if (over > 0.0) {
                p += CEILING_WEIGHT * sq(over / tauM);
            }
        }

        // ordering: only meaningful when both modes actually carry amplitude
        double ORDER_WEIGHT = 5000.0;
        double ampF = 1.0 - sf2 / getSN();
        double ampS = 1.0 - ss2;
        if (ampF > 1.0e-6 && ampS > 1.0e-6) {
            p += sq(Math.max(0.0, tauF - tauS) / tauM) * ORDER_WEIGHT;
        }
        return p;
    }

    @Override
    public double[] getStart() {
        if (includeEx) {
            return getParValues(targetTau, 0.5, slowLimit() / 2.0, 0.5, targetTau / 4.0, 2.0);
        } else {
            return getParValues(targetTau, 0.8, slowLimit() / 2.0, 0.5, targetTau / 4.0);
        }
    }

    @Override
    public double[] getLower() {
        final double[] lower;
        if (includeEx) {
            lower = getParValues(tauLower(), 0.0, ORDERPARS.TAUF.getLowerBound(this),
                    0.0, ORDERPARS.TAUS.getLowerBound(this), 0.0);
        } else {
            lower = getParValues(tauLower(), 0.0, ORDERPARS.TAUF.getLowerBound(this),
                    0.0, ORDERPARS.TAUS.getLowerBound(this));
        }
        if (thresholdedPars != null) {
            thresholdedPars.threshold(lower, true, fitTau);
        }
        return lower;
    }

    @Override
    public double[] getUpper() {
        final double[] upper;
        if (includeEx) {
            upper = getParValues(tauUpper(), 1.0, slowLimit(), 1.0, targetTau / 2.0, 100.0);
        } else {
            upper = getParValues(tauUpper(), 1.0, slowLimit(), 1.0, targetTau / 2.0);
        }
        if (thresholdedPars != null) {
            thresholdedPars.threshold(upper, false, fitTau);
        }

        return upper;
    }

    @Override
    public int getNumber() {
        return 7;
    }

    @Override
    public String getName() {
        if (sN > 8.0) {
            return "modelD2sf";
        } else {
            return "model2sf";
        }
    }

    public void applyThreshold(ThresholdedPars thresholdedPars) {
        this.thresholdedPars = thresholdedPars;
    }

    public record ThresholdedPars(boolean slow, boolean fast) {
        public boolean anyChanged() {
            return slow || fast;
        }

        /*
                this.sf2 = pars[parStart];
        this.tauF = pars[parStart + 1];
        this.ss2 = pars[parStart + 2];
        this.tauS = pars[parStart + 3];
    }

         */
        public void threshold(double[] bound, boolean lower, boolean fitTaau) {
            int start = fitTaau ? 1 : 0;
            double tauLimit = lower ? 0.0 : 1.0e-6;
            double ssLimit = lower ? 1.0 - 1.0e-6 : 1.0;
            if (fast) {
                bound[start + 1] = tauLimit;
            }
            if (slow) {
                bound[start + 2] = ssLimit;
                bound[start + 3] = tauLimit;
            }
        }
    }

    /**
     * Apply the soft-threshold rule where the optimizer's gradients vanish.
     * Returns true if anything moved, so the caller knows to refit.
     */
    public ThresholdedPars calcThreshold(double[] crlbNow, double stringency) {
        boolean changedSlow = false;
        boolean changedFast = false;
        if (tauS > 0.0) {
            double c = crlbNow[ORDERPARS.TAUS.index()];
            double snr = (c > 0.0 && !Double.isInfinite(c)) ? tauS / c : 0.0;
            double cA = crlbNow[ORDERPARS.SS2.index()];
            double snrAmp = (cA > 0.0 && !Double.isInfinite(cA)) ? (1.0 - ss2) / cA : 0.0;
            if (snr < stringency && snrAmp < stringency) {                tauS = 0.0;          // the slow mode stands or falls
                ss2 = 1.0;           // as one unit
                changedSlow = true;
            }
        }
        if (tauF > 0.0) {
            double c = crlbNow[ORDERPARS.TAUF.index()];
            double snr = (c > 0.0 && !Double.isInfinite(c)) ? tauF / c : 0.0;
            if (snr < stringency) {
                tauF = 0.0;          // Sf2 stays free — it is always present
                changedFast = true;
            }
        }
        return new ThresholdedPars(changedSlow, changedFast);
    }
}
