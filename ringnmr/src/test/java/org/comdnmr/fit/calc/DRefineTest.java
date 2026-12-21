/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package org.comdnmr.fit.calc;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.ConcurrentHashMap;

import org.apache.commons.math3.optim.PointValuePair;
import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;
import org.comdnmr.data.DataIO;
import org.comdnmr.data.DynamicsSource;
import org.comdnmr.datasets.ParameterSet;
import org.comdnmr.modelfree.*;
import org.comdnmr.modelfree.RelaxFit.DiffusionType;
import org.comdnmr.modelfree.models.*;
import org.comdnmr.util.CoMDOptions;
import org.comdnmr.util.CoMDPreferences;
import org.junit.Before;
import org.junit.Test;
import org.junit.Assert;
import org.nmrfx.chemistry.Atom;
import org.nmrfx.chemistry.MoleculeFactory;
import org.nmrfx.chemistry.relax.OrderParSet;

/**
 *
 * @author Martha
 */
public class DRefineTest {

    //    private final double[] guesses = {0.75 * Di, Di, 1.25 * Di, Math.PI / 2, Math.PI / 2, Math.PI / 2};
//    private final double[] guesses = {4.4170 * 1e7, 4.5832 * 1e7, 6.0129 * 1e7, Math.toRadians(98.06),
//            Math.toRadians(68.64), Math.toRadians(77.42)};
    private final double[] fields = {400.0e6, 500e6, 600e6, 700e6, 800.0e6};

    @Before
    public void clearActiveMolecule() {
        var mol = MoleculeFactory.getActive();
        if (mol != null) {
            mol.relaxationSetMap().clear();
            for (Atom atom : mol.getAtomArray()) {
                atom.getRelaxationData().clear();
            }
        }
    }
    private Map<String, MolDataValues> loadVectors(String vectorFileName) throws IOException {
        File file = new File(vectorFileName);
        Path path = file.toPath();
        Map<String, MolDataValues> molValues = new TreeMap<>();
        DynamicsSource dynamicsSourceFactory = new DynamicsSource(true, true, true, true);
        CoMDPreferences.setOptimizer("CMAES");
        Files.lines(path).forEach(line -> {
            String[] fields = line.split("\t");
            if (fields.length == 5) {
                int iRes = Integer.valueOf(fields[0]);
                String chain = "A";
                String atomSpecifier = chain + ":" + iRes + ".H";
                double[] v = new double[3];
                v[0] = Double.valueOf(fields[2]);
                v[1] = Double.valueOf(fields[3]);
                v[2] = Double.valueOf(fields[4]);
                R1R2NOEMolDataValues molDataValue = new R1R2NOEMolDataValues(atomSpecifier, v,
                        dynamicsSourceFactory);
                molValues.put(atomSpecifier, molDataValue);
            }
        });

        return molValues;
    }

    private void loadData(String relaxDataFileName, Map<String, MolDataValues> molDataValues) throws IOException {

        File relaxFile = new File(relaxDataFileName);
        Path relaxPath = relaxFile.toPath();
        Map<Integer, Integer> fieldMap = new HashMap<>();
        Files.lines(relaxPath).forEach(line -> {
            String[] fields = line.split("\\s+");
            if (fields.length == 11) {
                int iRes = Integer.valueOf(fields[0]);
                String chain = fields[1];
                String resSpecifier = chain + ":" + iRes + ".H";
                MolDataValues molData = molDataValues.get(resSpecifier);
                if (molData == null) {
                    System.out.println("no res " + resSpecifier);
                } else {
                    double field = Double.valueOf(fields[4]);
                    String e1 = fields[3];
                    String e2 = fields[2];
                    RelaxEquations relaxObj = RelaxEquations.getRelaxEquations(field * 1e6, e1, e2);

                    double r1 = Double.valueOf(fields[5]);
                    double r1Error = Double.valueOf(fields[6]);
                    double r2 = Double.valueOf(fields[7]);
                    double r2Error = Double.valueOf(fields[8]);
                    double noe = Double.valueOf(fields[9]);
                    double noeError = Double.valueOf(fields[10]);
                    R1R2NOEDataValue dValue = new R1R2NOEDataValue(molData, r1, r1Error, r2, r2Error, noe, noeError, relaxObj);
                    molData.addData(dValue);
                }
            }
        });
        Iterator<Map.Entry<String, MolDataValues>> iter = molDataValues.entrySet().iterator();
        while (iter.hasNext()) {
            Map.Entry<String, MolDataValues> entry = iter.next();
            if (entry.getValue().getData().isEmpty()) {
                iter.remove();
            }

        }
    }

    public double[] scalePars(double[] pars, int nDiffPars) {
        double[] scaledPars = new double[pars.length];
        for (int p = 0; p < pars.length; p++) {
            double newPar = pars[p];
            if (p < nDiffPars) {
                newPar /= 1.0e7;
            } else if (p >= nDiffPars) {
                newPar *= 180.0 / Math.PI;
            }
            scaledPars[p] = newPar;
        }
        return scaledPars;
    }

    private Map<String, MolDataValues> loadTestData() {
        try {
            Map<String, MolDataValues> molDataValues = loadVectors("src/test/data/1P7F_A_vectors.txt");
            loadData("src/test/data/1P7F_data.txt", molDataValues);
            return molDataValues;
        } catch (IOException ex) {
            System.out.println(ex.getMessage());
            return null;
        }

    }

    @Test
    public void testDeuteriumD1J() {
        MFModelIso1 model = new MFModelIso1();
        model.setSScale(9.0);

        double[] hFreqs = {100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 700.0, 800.0, 900.0, 1000.0};
        double[] omegas = new double[hFreqs.length * 2 + 1];

        for (int i = 0; i < hFreqs.length; i++) {
            omegas[i * 2 + 1] = 1.0e6 * hFreqs[i] * RelaxEquations.GAMMA_D / RelaxEquations.GAMMA_H * 2.0 * Math.PI;
            omegas[i * 2 + 2] = omegas[i * 2 + 1] * 2;
        }
        Arrays.sort(omegas);
        double[] pars = {7.0, 1.0};
        var jValues = model.calc(omegas, pars);
        for (int i = 0; i < omegas.length; i++) {
            System.out.printf("%9.4f %9.4f\n", omegas[i] * 1.0e-9, Math.log10(jValues[i] * 1.0e9));
        }
    }

    @Test
    public void testDeuteriumD1fJ() {
        MFModelIso1f model = new MFModelIso1f();
        model.setSScale(9.0);
        double[] hFreqs = {100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 700.0, 800.0, 900.0, 1000.0};
        double[] omegas = new double[hFreqs.length * 2 + 1];

        for (int i = 0; i < hFreqs.length; i++) {
            omegas[i * 2 + 1] = 1.0e6 * hFreqs[i] * RelaxEquations.GAMMA_D / RelaxEquations.GAMMA_H * 2.0 * Math.PI;
            omegas[i * 2 + 2] = omegas[i * 2 + 1] * 2;
        }
        Arrays.sort(omegas);
        double[] pars = {12.411, 0.471, 44.9e-3};
        var jValues = model.calc(omegas, pars);
        for (int i = 0; i < omegas.length; i++) {
            System.out.printf("%9.4f %9.4f\n", omegas[i] * 1.0e-9, Math.log10(jValues[i] * 1.0e9));
        }
    }

    public void testIsoModel(RelaxFit relaxFit, int modelNum) {
        DRefineTest.this.testIsoModel(relaxFit, modelNum, null);
    }

    public void testIsoModel(RelaxFit relaxFit, int modelNum, String matchSpec) {
        double tau = 5.0e-9;
        MFModelIso model;
//            public MFModelIso1(boolean fitTau, double targetTau, double tauFraction,
//            boolean includeEx) {

        switch (modelNum) {
            case 1:
                model = new MFModelIso1(!relaxFit.isUseGlobalTau(), tau, 0.1, false);
                break;
            case 2:
                model = new MFModelIso1f(!relaxFit.isUseGlobalTau(), tau, 0.1, false);
                break;
            case 5:
                model = new MFModelIso2s(!relaxFit.isUseGlobalTau(), tau, 0.1, false);
                break;
            case 6:
                model = new MFModelIso2sf(!relaxFit.isUseGlobalTau(), tau, 0.1, false);
                break;
            default:
                model = new MFModelIso1(!relaxFit.isUseGlobalTau(), tau, 0.1, false);
        }
        DRefineTest.this.testIsoModel(relaxFit, model, matchSpec);
    }

    public void testIsoModel(RelaxFit relaxFit, MFModelIso model, String matchSpec) {
        Map<String, MolDataValues> molData = loadTestData();
        Map<String, MolDataValues> molDataRes = new TreeMap<>();
        for (String key : molData.keySet()) {
            if ((matchSpec != null) && !key.equals(matchSpec)) {
                continue;
            }
            molDataRes.clear();
            MolDataValues resData = molData.get(key);
            doModelFit(model, relaxFit, resData, key, null);
        }
    }

    double[] doModelFit(MFModelIso model, RelaxFit relaxFit, MolDataValues resData, String key, double[] start) {
        Map<String, MolDataValues> molDataRes = new TreeMap<>();
        double[] values = null;
        if (!resData.getData().isEmpty()) {
            resData.setTestModel(model);
            molDataRes.put(key, resData);
            relaxFit.setRelaxData(molDataRes);
            if (start == null) {
                start = model.getStart();
            }
            double[] lower = model.getLower();
            double[] upper = model.getUpper();
            Optional<PointValuePair> fitOpt = relaxFit.fitResidueToModel(start, lower, upper, 1);
            if (fitOpt.isPresent()) {
                values = fitOpt.get().getPoint();
                Score score = relaxFit.score(values, true);
                values = model.getStandardPars(values);
            }
            relaxFit.reportValue(values);
        }
        return values;
    }

    double[] getCurrentTruePars(ParameterSet parameterSet) {
        double tauM = parameterSet.tauM();
        double tauS = parameterSet.modelParams().get("Tau_s");
        double tauF = parameterSet.modelParams().get("Tau_f");
        double ss2 = parameterSet.modelParams().get("Ss2");
        double sf2 = parameterSet.modelParams().get("Sf2");
        double[] parValues = {tauM, sf2, tauF, ss2, tauS};
        return parValues;
    }

    private void dumpCRLB(double[] crlb, String message) {
        if (crlb != null) {
            System.out.print(message + ": ");
            for (int i = 0; i < crlb.length; i++) {
                System.out.print(" " + crlb[i]);
            }
            System.out.println();
        } else {
            System.out.println("crlb null");
        }

    }

    public void dumpFit(double[] values, double[] parValues, List<String> parNames) {
        System.out.println("Par Fit Known");
        for (int i = 0; i < values.length; i++) {
            System.out.printf("%s %.4f %.4f\n", parNames.get(i), values[i], parValues[i]);
        }

    }

    @Test
    public void testModel2sf() throws IOException {
        File file = new File("src/test/data/sim_relax_data.csv");
        DataIO.loadRelaxationTextFile(file);
        FitR1R2NOEModel fitModel = new FitR1R2NOEModel();
        var data = fitModel.getData(false);
        File truthFile = new File("src/test/data/sim_relax_truth.csv");
        List<ParameterSet> parameterSets = ParameterSet.fromFile(truthFile, "2sf");
        Map<Integer, ParameterSet> parameterSetMap = new HashMap<>();
        for (ParameterSet parameterSet : parameterSets) {
            parameterSetMap.put(parameterSet.residueNumber(), parameterSet);
        }

        RelaxFit relaxFit = new RelaxFit();
        double tau = 10.0;
        MFModelIso2sf model = new MFModelIso2sf(true, tau, 0.1, false);

        for (var d : data.entrySet()) {
            String key = d.getKey();
            if (!key.equals("1:37.N")) {
                continue;
            }
            System.out.println(key);
            Integer residueNum = Integer.valueOf(key.split(":")[1].split("\\.")[0]);
            ParameterSet parameterSet = parameterSetMap.get(residueNum);
            double[] parValues = getCurrentTruePars(parameterSet);
            var parNames = model.getParNames();

            MolDataValues molDataValues = d.getValue();
            IO.println(data.get(key));

            double[] crlb = relaxFit.calcCRLB(molDataValues, model);
            dumpCRLB(crlb, "crlb with start");
            relaxFit.setUseLambda(true);
            double lambdaScale = 8.0;
            relaxFit.setLambdas(lambdaScale);
            model.updateCRLB(crlb);

            double[] values = doModelFit(model, relaxFit, molDataValues, key, null);
            System.out.println("Pass 1 Fit");
            dumpFit(values, parValues, parNames);
            crlb = relaxFit.calcCRLB(molDataValues, model, values);
            model.updateCRLB(crlb);
            dumpCRLB(crlb, "crlb after pass 1 fit");
            model.updateTermWeights();

            values = doModelFit(model, relaxFit, molDataValues, key, values);
            System.out.println("Pass 2 Fit");
            dumpFit(values, parValues, parNames);
            crlb = relaxFit.calcCRLB(molDataValues, model, values);
            dumpCRLB(crlb, "crlb after pass 2 fit");
            model.updateTermWeights();

            values = doModelFit(model, relaxFit, molDataValues, key, values);
            System.out.println("Pass 3 Fit");
            dumpFit(values, parValues, parNames);
            crlb = relaxFit.calcCRLB(molDataValues, model, values);
            dumpCRLB(crlb, "crlb after pass 3 fit");

            MFModelIso2sf.ThresholdedPars tPars = model.calcThreshold(crlb, 1.0);
            System.out.println(tPars);
            if (tPars.anyChanged()) {
                model.applyThreshold(tPars);
                relaxFit.setLambdas(0.0);
                values = doModelFit(model, relaxFit, molDataValues, key, values);
                dumpFit(values, parValues, parNames);
                crlb = relaxFit.calcCRLB(molDataValues, model, values);
                dumpCRLB(crlb, "crlb after pass 3 fit");
            }

            Assert.assertArrayEquals(parValues, values, 0.1);
        }
    }

    public R1R2NOEStructureValues getData(String fileName) throws IOException {
        File file = new File(fileName);
        DataIO.loadRelaxationTextFile(file);
        FitR1R2NOEModel fitModel = new FitR1R2NOEModel();
        var data = fitModel.getData(false);
        return data;
    }

    @Test
    public void testModel2sfReg() throws IOException {
        File truthFile = new File("src/test/data/trial_truth.csv");
        List<ParameterSet> parameterSets = ParameterSet.fromFile(truthFile, "2sf");
        Map<Integer, ParameterSet> parameterSetMap = new HashMap<>();
        for (ParameterSet parameterSet : parameterSets) {
            parameterSetMap.put(parameterSet.residueNumber(), parameterSet);
        }

        double tau = 10.0;
        double lambdaScale = 32.0;
        double stringency = 0.5;
        boolean fitTauM = true;

        FitSpec.Builder<?> builder;
        builder = new RegularizationFitSpec.Builder()
                .useMedian(true)
                .lambdaScale(lambdaScale)
                .fitTauM(fitTauM)
                .tauM(10.1)
                .tauMFraction(0.5)
                .stringency(stringency)
                .bootstrapMode(FitSpec.BootstrapMode.PARAMETRIC)
                .complexityMode(FitSpec.ComplexityMode.HYBRID)
                .nReplicates(10);

        FitSpec fitSpec = builder.build();
        Map<String, OrderParSet> orderParSetMap = new ConcurrentHashMap<>();
        CoMDOptions options = new CoMDOptions(true);
        int nTry = 5;

        System.out.println("NTRY " + nTry + " " + options.getStartRadius());


        List<Score> results = new ArrayList<>();
        List<String> parNames = null;
        double[] parValues = null;
        int iter = -1;
        List<String> rowInfo = new ArrayList<>();
        int nSeeds = 10;
        Map<String, ModelFitResult[]> fitResults = new HashMap<>();
        for (int s = 0; s < nSeeds; s++) {
            iter++;
            var mol = MoleculeFactory.getActive();
            if (mol != null) {
                mol.relaxationSetMap().clear();
                for (Atom atom : mol.getAtomArray()) {
                    atom.getRelaxationData().clear();     // exact accessor name may differ
                }
            }
            MFModelIso2sf model = new MFModelIso2sf(fitTauM, tau, 0.25, false);
            parNames = model.getParNames();
            var data = getData("src/test/data/trial_relax_n0.5_s" + s + ".csv");
            for (var d : data.entrySet()) {
                String key = d.getKey();
                if (!key.equals("1:37.N")) {
                    continue;
                }
                ModelFitResult[] modelFitResults = fitResults.computeIfAbsent(key, k -> new ModelFitResult[nSeeds]);
                Integer residueNum = Integer.valueOf(key.split(":")[1].split("\\.")[0]);
                ParameterSet parameterSet = parameterSetMap.get(residueNum);
                parValues = getCurrentTruePars(parameterSet);

                MolDataValues molDataValues = d.getValue();
                RelaxFit relaxFit = fitSpec.initRelaxFit(key, molDataValues);
                System.out.printf("iter %d  nData %d  nJ %d%n",
                        s, molDataValues.getData().size(), molDataValues.getNSpectralDensities());
                System.out.printf("iter %d seed %d  wTerm2 %.6f  wTerm3 %.6f  sf2 %.4f ss2 %.4f tauF %.4f tauS %.4f%n",
                        iter, s, model.getWTerm2(), model.getWTerm3(),
                        model.getSf2(), model.getSs2(), model.getTauF(), model.getTauS());



                model.applyThreshold(null);


                relaxFit.setRelaxData(key, molDataValues);
                molDataValues.setTestModel(model);

                ModelFitResult fitResult = fitSpec.fit(key, molDataValues, orderParSetMap);
                modelFitResults[s] = fitResult;
                RegularizationFitSpec.FitOnceResult fitOnceResult = ((RegularizationFitSpec) fitSpec).doFit(model, relaxFit, molDataValues, key, null, nTry);


                if (true) {
                    System.out.println("FIT " +  fitResult.orderPar().toString());
                    Score score = fitOnceResult.score();
                    double[] crlb = fitOnceResult.crlb();

                    int kS = MFModelIso2sf.ORDERPARS.TAUS.index();
                    int kSs2 = MFModelIso2sf.ORDERPARS.SS2.index();
                    double cS = crlb[kS];
                    double cSs2 = crlb[kSs2];
                    int start = fitTauM ? 1 : 0;
                    double tM = fitTauM ? score.getPars()[0] : 10.0;
                    double sf2 = score.getPars()[start];
                    double tF = score.getPars()[start+1];
                    double ss2 = score.getPars()[start+2];
                    double tS = score.getPars()[start+3];
                    double snrS = (cS > 0.0 && !Double.isInfinite(cS)) ? tS / cS : 0.0;

                    System.out.printf("CRLBDIAG key %s try %d tauS %.6f cS %.6e snrS %.4f ss2 %.6f css2 %.6f tauF %.6f sf2 %.6f tauM %.6f keep %s rms %.3f%n",
                            key, 0, tS, cS, snrS, ss2, cSs2, tF, sf2, tM,
                            (snrS < lambdaScale ? "WOULD_SNAP" : "keep"), score.rms());
                }

                dumpFit(fitOnceResult.score().getPars(), parValues, parNames);
                results.add(fitOnceResult.score());
                rowInfo.add(key + " " + s);

            }
        }

        for (var entry : fitResults.entrySet()) {
            String key = entry.getKey();
            ModelFitResult[] modelFitResults = entry.getValue();
            for (String par : parNames) {
                DescriptiveStatistics dStat = new DescriptiveStatistics();
                DescriptiveStatistics eStat = new DescriptiveStatistics();
                for (int i = 0; i < modelFitResults.length; i++) {
                    ModelFitResult modelFitResult = modelFitResults[i];
                    Double v = modelFitResult.orderPar().getValue(par);
                    Double err = modelFitResult.orderPar().getError(par);
                    dStat.addValue(v);
                    eStat.addValue(err);
                }
                System.out.printf("%7s %7.4f %7.4f %7.4f\n", par, dStat.getMean(), dStat.getStandardDeviation(), eStat.getPercentile(50));
            }
        }

        for (var name : parNames) {
            System.out.printf("%s ", name);
        }
        System.out.println("rms");
        for (var v : parValues) {
            System.out.printf("%.4f ", v);
        }
        System.out.println("0.0");
        for (int i=0;i<rowInfo.size();i++) {
            Score score = results.get(i);
            for (double v : score.getPars()) {
                System.out.printf("%.4f ", v);
            }
            System.out.printf("%.4f %s\n", score.rms(),rowInfo.get(i));
        }
    }

    @Test
    public void testModel6OneRes() {
        System.out.println("test constrain 5 res");

        RelaxFit relaxFit = new RelaxFit();
        relaxFit.setUseGlobalTau(true);
        relaxFit.setGlobalTau(3.27e-9);
        DRefineTest.this.testIsoModel(relaxFit, 2, "A44");
    }

    @Test
    public void testModel1() {
        System.out.println("test 1");
        RelaxFit relaxFit = new RelaxFit();
        testIsoModel(relaxFit, 1);
    }

    @Test
    public void testModel6Constrain() {
        System.out.println("test constrain 6");

        RelaxFit relaxFit = new RelaxFit();
        relaxFit.setUseGlobalTau(true);
        relaxFit.setGlobalTau(3.27e-9);
        testIsoModel(relaxFit, 6);
    }

    @Test
    public void testModel2() {
        System.out.println("test 2");
        RelaxFit relaxFit = new RelaxFit();
        testIsoModel(relaxFit, 2);
    }

    @Test
    public void testModel5() {
        System.out.println("test 5");
        RelaxFit relaxFit = new RelaxFit();
        testIsoModel(relaxFit, 5);
    }

    @Test
    public void testModel6() {
        System.out.println("test 6");
        RelaxFit relaxFit = new RelaxFit();
        testIsoModel(relaxFit, 6);
    }

    @Test
    public void testMultiResidueModel() {
        System.out.println("test multi 1");

        RelaxFit relaxFit = new RelaxFit();
        relaxFit.setUseGlobalTau(true);
        Map<String, MolDataValues> molData = loadTestData();
        double tau = 5.0e-9;
        Map<String, MolDataValues> molDataRes = new TreeMap<>();
        int nModelPars = 0;
        for (String key : molData.keySet()) {
            MolDataValues resData = molData.get(key);
            MFModelIso model = new MFModelIso1(false, 0.1, 0.0, false);
            if (!resData.getData().isEmpty()) {
                nModelPars += model.getNPars();
                resData.setTestModel(model);
                molDataRes.put(key, molData.get(key));
            }
        }
        int nGuesses = 1 + nModelPars;

        double[] guesses = new double[nGuesses];
        double[] lower = new double[nGuesses];
        double[] upper = new double[nGuesses];

        int start = 1;
        for (String key : molDataRes.keySet()) {
            MolDataValues resData = molData.get(key);
            MFModelIso model = (MFModelIso) resData.getTestModel();
            double[] resStart = model.getStart();
            double[] resLower = model.getLower();
            double[] resUpper = model.getUpper();

            System.arraycopy(resStart, 0, guesses, start, resStart.length);
            System.arraycopy(resLower, 0, lower, start, resStart.length);
            System.arraycopy(resUpper, 0, upper, start, resStart.length);
            start += resStart.length;
        }
        guesses[0] = tau;
        lower[0] = tau / 4.0;
        upper[0] = tau * 4.0;
        relaxFit.setRelaxData(molDataRes);
        PointValuePair fitResult = relaxFit.fitMultiResidueToModel(guesses, lower, upper, 1);
        double[] values = fitResult.getPoint();
        double score = fitResult.getValue();
        for (double val : values) {
            System.out.println(val + " ");
        }
        System.out.println(score);

    }

    @Test
    public void testValueDMat1() {
        RelaxFit relaxFit = new RelaxFit();
        Map<String, MolDataValues> molData = loadTestData();
        for (MolDataValues molDataValue : molData.values()) {
            MFModelAniso1 model = new MFModelAniso1(DiffusionType.ANISOTROPIC, molDataValue.getVector());
            molDataValue.setTestModel(model);
        }
        relaxFit.setRelaxData(molData);
        relaxFit.setDiffusionType(DiffusionType.ANISOTROPIC);
        double[] pars = {4.4170 * 1e7, 4.5832 * 1e7, 6.0129 * 1e7, Math.toRadians(98.06),
                Math.toRadians(68.64), Math.toRadians(77.42)};

        double value = relaxFit.valueDMat(pars, null);
        System.out.println("value " + value);
        Assert.assertEquals(0.0, value, 0.11);
    }

    @Test
    public void testValueDMatFile() {
        RelaxFit relaxFit = new RelaxFit();
        Map<String, MolDataValues> molData = loadTestData();
        relaxFit.setRelaxData(molData);
        double tauCGuess = 3.3e-9;

        double[] rotDifPars = {4.4170, 4.5832, 6.0129, 98.06, 68.64, 77.42};
        double[] deltas = {0.125, 0.125, 0.125, 2.0, 6.0, 50.0};
        double bestFitRMS = Double.MAX_VALUE;
        double[] bestGuesses = null;
        double[] bestFitPars = null;
        DiffusionType bestType = null;
        double isoD = 1.0 / (6.0 * tauCGuess);
        for (DiffusionType diffType : DiffusionType.values()) {
            for (MolDataValues molDataValue : molData.values()) {
                MFModel model;
                if (diffType == DiffusionType.ISOTROPIC) {
                    model = new MFModelIso1();
                } else {
                    model = new MFModelAniso1(diffType, molDataValue.getVector());
                }
                molDataValue.setTestModel(model);
            }
            int nPars = diffType.getNAnglePars() + diffType.getNDiffusionPars();
            double[] guess = new double[nPars];
            relaxFit.setDiffusionType(diffType);
            System.arraycopy(diffType.getGuess(isoD), 0, guess, 0, diffType.getNDiffusionPars());
            int nGuesses = diffType.getNAngleGuesses();
            for (int iGuess = 0; iGuess < nGuesses; iGuess++) {
                double[] angleGuess = diffType.getAngles(iGuess);
                System.arraycopy(angleGuess, 0, guess, diffType.getNDiffusionPars(), diffType.getNAnglePars());
                PointValuePair fitResult = relaxFit.fitDiffusion(guess);
                double fitRMS = fitResult.getValue();
                double[] scaledGuesses = scalePars(guess, diffType.getNDiffusionPars());
                double[] fitPars = relaxFit.getPars();
                Arrays.sort(fitPars, 0, diffType.getNDiffusionPars());
                double[] scaledPars = scalePars(fitPars, diffType.getNDiffusionPars());

                System.out.println("RMS: " + fitRMS + " " + diffType + " guess " + iGuess);
                System.out.println("Scaled guesses, Fit Pars, RotDif Pars: ");
                for (int i = 0; i < scaledGuesses.length; i++) {
                    System.out.printf("guess %7.3f best Fit %7.3f RotDif %7.3f\n",
                            scaledGuesses[i], scaledPars[i], rotDifPars[i]);
                }
                System.out.println();
                if (fitRMS < bestFitRMS) {
                    bestGuesses = guess.clone();
                    bestFitRMS = fitRMS;
                    bestFitPars = fitPars.clone();
                    bestType = diffType;
                }
            }
        }
        relaxFit.setDiffusionType(bestType);
        double[][] D = relaxFit.parsToD(bestFitPars, bestType);
        double[][] VT = relaxFit.parsToVT(bestFitPars, bestType);

        double[] scaledBestGuesses = scalePars(bestGuesses, bestType.getNDiffusionPars());
        double[] scaledBestFitPars = scalePars(bestFitPars, bestType.getNDiffusionPars());

        System.out.println("\nbest Fit RMS: " + bestFitRMS + " " + bestType.toString());
        System.out.println("Scaled best guesses, best Fit Pars, RotDif Pars: ");
        for (int i = 0; i < scaledBestGuesses.length; i++) {
            System.out.printf("guess %7.3f best Fit %7.3f RotDif %7.3f\n",
                    scaledBestGuesses[i], scaledBestFitPars[i], rotDifPars[i]);
        }
        System.out.println();
        Assert.assertEquals(0.1, bestFitRMS, 0.01);
        for (int i = 0; i < scaledBestGuesses.length; i++) {
            Assert.assertEquals(rotDifPars[i], scaledBestFitPars[i], deltas[i]);
        }
        Assert.assertEquals(bestType, DiffusionType.ANISOTROPIC);
        //  relaxFit.dumpValues(bestFitPars);

    }

}
