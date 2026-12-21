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

import java.util.List;

/**
 *
 * @author brucejohnson
 */
public abstract class MFModel {

    /**
     * Boundary between the fast and slow internal channels, as a fraction of the
     * tumbling time. At the reference tau_M of 10 ns this reproduces the 0.15 ns
     * split that was previously hard-coded, but it now tracks tau_M, so the fast
     * box does not swallow a growing share of the resolvable range as the
     * molecule gets larger. See {@link MFModelIso#slowLimit()}.
     */
    public final static double SLOW_LIMIT_FRACTION = 0.015;

    /** Tumbling time assumed when targetTau has not been set (ns). */
    public final static double REFERENCE_TAU_M = 10.0;
    int nPars;
    boolean fitTau;
    boolean includeEx;
    double targetTau;

    public abstract double[] calc(double[] omegas, double[] pars);

    public abstract double[] calc(double[] omega);

    public double[] getParValues(double... parValues) {
        int n = getNPars();
        int start = fitTau ? 0 : 1;
        double[] values = new double[n];
        System.arraycopy(parValues, start, values, 0, n);
        return values;
    }

    public abstract List<String> getParNames();

    public abstract double[] getLower();

    public abstract double[] getUpper();

    public double constraintPenalty() {
        return 0.0;
    }

    public double calcWeight() {
        return 0.0;
    }

    public double getComplexityS2F() {
        return 0.0;
    }

    public double getComplexityS2S() {
        return 0.0;
    }

    public double getComplexityTauF() {
        return 0.0;
    }

    public double getComplexityTauS() {
        return 0.0;
    }

    public boolean includesEx() {
        return includeEx;
    }

    public int getNPars() {
        return (fitTau) ? nPars + 1 : nPars;
    }

    public abstract int getNumber();

    public String getName() {
        return "model" + getNumber();
    }
}
