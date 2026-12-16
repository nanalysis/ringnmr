//ringnmr/src/main/java/org/comdnmr/util/traindata/DataGenerator.java
//Simon Hulse
//simonhulse@protonmail.com
//Last Edited: Tue 05 Nov 2024 03:47:56 PM EST

/**
 *
 *  @author simonhulse
 */

package org.comdnmr.util.traindata;

import org.comdnmr.eqnfit.R1RhoEquation;
import org.comdnmr.util.DataUtil;
import org.comdnmr.util.traindata.samplers.*;
import org.comdnmr.util.traindata.dependants.*;

import org.comdnmr.eqnfit.CESTEquation;
import org.comdnmr.eqnfit.CPMGEquation;
import org.comdnmr.eqnfit.EquationType;

import com.fasterxml.jackson.core.type.TypeReference;
import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;

import org.apache.commons.lang3.ArrayUtils;
import org.apache.commons.math3.distribution.NormalDistribution;
import org.apache.commons.math3.analysis.interpolation.SplineInterpolator;
import org.apache.commons.math3.analysis.polynomials.PolynomialSplineFunction;
import org.apache.commons.text.StringSubstitutor;

import java.io.File;
import java.io.IOException;

import java.util.*;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

import java.util.regex.Matcher;
import java.util.regex.Pattern;


public class DataGenerator {

    static private final ObjectMapper objectMapper = new ObjectMapper();
    private final JsonNode config;
    private final int nDatasets;
    private final int nNoiseDuplicates;

    // >>> NPZ SHARD OUTPUT (optional "npz" block in the config) >>>
    private final JsonNode npzConfig;
    // one builder per split ("train", "validation", "test") when out_dir contains {split}, else one ("all")
    private Map<String, NpzShardBuilder> shardBuilders;
    private NpzShardBuilder shardBuilder;   // builder for the dataset currently being generated
    // <<<

    private final Random random = new Random();
    // false for experiments whose variable is not B0 (e.g. CEST/R1rho, where it is the B1 field):
    // relaxation rates are then the same for every condition instead of increasing with the variable
    private boolean ratesVaryWithVariable = true;
    private final NormalDistribution standardNormal = new NormalDistribution(0.0, 1.0);
    // parameter samplers that draw uniformly in ln(value) (4th element "log" in the enum entry)
    private final Set<Sampler> logUniformSamplers = Collections.newSetFromMap(new IdentityHashMap<>());
    // parameter samplers whose value is a factor times another parameter ("relative_to:NAME")
    private final Map<Sampler, String> relativeTo = new IdentityHashMap<>();
    private final Pattern R1Matcher = Pattern.compile("^R1.*");
    private final Pattern R2Matcher = Pattern.compile("^R2.*");

    private Iterator<String[]> iterator;

    private Integer parSize;
    private Integer depSize;
    private Integer xSize;
    private Integer varSize;
    private List<Double> xValuesInterpolation;

    public String currentExperimentName;
    public String currentEnumName;
    String dataDirectoryTemplate;
    String dataPathTemplate;

    public static List<Double> getInterpolatedProfile(
        List<Double> yValues,
        List<Double> xValues,
        List<Double> xValuesInterpolation
    ) {
        int nValues = yValues.size();
        double[] xValuesArray = ArrayUtils.toPrimitive(xValues.toArray(new Double[nValues]));
        double[] yValuesArray = ArrayUtils.toPrimitive(yValues.toArray(new Double[nValues]));
        SplineInterpolator splineInterpolator = new SplineInterpolator();
        PolynomialSplineFunction spline = splineInterpolator.interpolate(xValuesArray, yValuesArray);

        List<Double> yInterpolated = new ArrayList<>();
        for (Double xValueInterpolation : xValuesInterpolation) {
            yInterpolated.add(spline.value(xValueInterpolation));
        }

        return yInterpolated;
    }

    public DataGenerator(String configFile) throws IOException, ReflectiveOperationException {
        config = objectMapper.readTree(new File(configFile));
        iterator = makeDataTypeIterator(config.get("data_types").fields());

        nDatasets = config.get("n_datasets").asInt();
        nNoiseDuplicates = config.get("n_noise_duplicates").asInt();
        dataDirectoryTemplate = config.get("enum_dir").asText();

        Map<String, String> sub = new HashMap<>();
        sub.put("root_dir", config.get("root_dir").asText());
        dataDirectoryTemplate = StringSubstitutor.replace(dataDirectoryTemplate, sub, "{", "}");

        dataPathTemplate = config.get("ring_data_path").asText();

        npzConfig = config.get("npz");
    }

    public String getDataDirectory() {
        Map<String, String> sub = new HashMap<>();
        sub.put("experiment", currentExperimentName);
        sub.put("enum", currentEnumName);
        return StringSubstitutor.replace(dataDirectoryTemplate, sub, "{", "}");
    }

    public String getDataPath() {
        Map<String, String> sub = new HashMap<>();
        sub.put("enum_dir", getDataDirectory());
        return StringSubstitutor.replace(dataPathTemplate, sub, "{", "}");
    }

    private Iterator<String[]> makeDataTypeIterator(Iterator<Map.Entry<String, JsonNode>> dataTypes) {
        List<String[]> dataList = new ArrayList<>();

        while (dataTypes.hasNext()) {
            Map.Entry<String, JsonNode> info = dataTypes.next();
            String experimentName = info.getKey();
            Iterator<Map.Entry<String, JsonNode>> enums = info.getValue().get("enums").fields();
            while (enums.hasNext()) {
                String enumName = enums.next().getKey();
                String[] dataInfo = new String[2];
                dataInfo[0] = experimentName;
                dataInfo[1] = enumName;
                dataList.add(dataInfo);
            }
        }

        return dataList.iterator();
    }

    public boolean hasAnotherDataset() {
        return iterator.hasNext();
    }

    public void nextDataset() {
        if (iterator.hasNext()) {
            String[] info = iterator.next();
            currentExperimentName = info[0];
            currentEnumName = info[1];
        } else {
            currentExperimentName = null;
            currentEnumName = null;
        }
    }

    public Map<String, Object> generateDataset() {
        if (currentExperimentName == null) {
            return null;
        }

        // >>> CONSTRUCT CLASSES TO GENERATE EXPERIMENT AND MODEL PARAMETERS >>>
        JsonNode experimentInfo = config.get("data_types").get(currentExperimentName);
        // Sampler for the x-values (nuCPMG for CPMG, transmitter offset for CEST)
        Sampler xValuesSampler = getXValuesSampler(experimentInfo);
        // Sampler for the variable (B0 for CPMG, B1 field for CEST)
        Sampler variableSampler = getVariableSampler(experimentInfo);
        // Constants are experiment parameters that are fixed for a given set
        // of profiles. For example, tau in CPMG.
        List<Sampler> constantSamplers = getConstantSamplers(experimentInfo);
        // Generators for experiment parameters that are needed, but are
        // directly related to the varaible.
        //
        // I included this specifically because `CPMGMQ` requires both the 1H
        // field and the heteronucleus field, and the heteronucleus field is of
        // course related to the 1H field by a scaling factor based on the
        // relevant gyromagnetic ratios.
        List<DependantGenerator> dependantGenerators = getDependantGenerators(experimentInfo);
        // Samplers for the model parameters, for example R2, kEx, pA, deltaCPPM in CPMGSLOW
        List<Sampler> parameterSamplers = getParameterSamplers(experimentInfo);
        // x-values used to interpolate the data
        xValuesInterpolation = getXValuesInterpolation(experimentInfo);
        // <<<

        setVarSize(variableSampler);
        setParSize(parameterSamplers);
        setDepSize(dependantGenerators);
        setXSize(constantSamplers);

        // >>> NPZ SHARD OUTPUT >>>
        List<String> condFeatureNames = null;
        boolean npzOnly = false;
        shardBuilder = null;
        shardBuilders = new LinkedHashMap<>();
        double testFraction = config.path("test_fraction").asDouble(0.0);
        double validationFraction = config.path("validation_fraction").asDouble(0.0);
        if (npzConfig != null) {
            condFeatureNames = jsonStringList(npzConfig.get("cond_features"));
            if (npzConfig.get("out_dir").asText().contains("{split}")) {
                for (String split : new String[]{"train", "validation", "test"}) {
                    shardBuilders.put(split, makeShardBuilder(parameterSamplers, condFeatureNames, split));
                }
            } else {
                shardBuilders.put("all", makeShardBuilder(parameterSamplers, condFeatureNames, "all"));
            }
            // npz_only: skip the in-memory lists and spline interpolation (saves memory and time)
            npzOnly = npzConfig.path("npz_only").asBoolean(false);
        }
        // <<<

        // >>> CONSTRUCT LISTS TO STORE DATASETS >>>
        DataList<List<Double>> xValueList = new DataList<>(xValuesSampler.name);

        DataList<List<List<Double>>> profileList = new DataList<>("profile");
        DataList<List<List<Double>>> profileNoisyList = new DataList<>("profile_noisy");
        DataList<List<List<Double>>> profileInterpolatedList = new DataList<>("profile_interpolation");

        List<DataList<Double>> parameterLists = initializeListsFromSamplers(parameterSamplers);
        DataList<List<Double>> variableList = new DataList<>(variableSampler.name);
        List<DataList<List<Double>>> dependantLists = initializeListsFromGenerators(dependantGenerators);
        List<DataList<Double>> constantLists = initializeListsFromSamplers(constantSamplers);
        // <<<

        EquationType cls = fetchEquationClass();

        int[][] map = makeMaps(parameterSamplers);
        ratesVaryWithVariable = experimentInfo.path("rates_vary_with_variable").asBoolean(true);
        // Probability that a condition keeps only a contiguous part of its x range, and the
        // smallest fraction of points it keeps (teaches the network about partial coverage)
        double xTruncateProb = experimentInfo.path("x_values_truncate_prob").asDouble(0.0);
        double xTruncateMinFraction = experimentInfo.path("x_values_truncate_min_fraction").asDouble(0.5);
        if (xTruncateProb > 0.0 && !npzOnly) {
            throw new RuntimeException("x_values_truncate_prob > 0 requires npz.npz_only = true");
        }

        // Fraction of datasets in which every condition gets its own, independently
        // sampled x values (default 0: all conditions share one set, as before).
        double xIndependentProb = experimentInfo.path("x_values_independent_prob").asDouble(0.0);
        if (xIndependentProb > 0.0 && !npzOnly) {
            throw new RuntimeException(
                "x_values_independent_prob > 0 requires npz.npz_only = true: "
                + "the original output format stores a single x array per dataset");
        }

        long nonFiniteSkipped = 0;
        for (int n = 0; n < this.nDatasets; n++) {
            // Sorted ascending: RelaxationRateGenerator assumes variables.get(0) is the lowest field
            List<Double> variables = new ArrayList<>(variableSampler.sample());
            Collections.sort(variables);

            // The number of conditions may change between datasets (e.g. 1-4 B1 fields from a
            // Choice sampler with minSamples < maxSamples): resize the parameter layout to match.
            if (variables.size() != varSize) {
                if (!npzOnly) {
                    throw new RuntimeException("a variable sampler with a varying number of values "
                        + "requires npz.npz_only = true (the original output assumes a fixed number)");
                }
                varSize = variables.size();
                setParSize(parameterSamplers);
                map = makeMaps(parameterSamplers);
            }

            List<Double> xValues = xValuesSampler.sample();
            boolean independentX = random.nextDouble() < xIndependentProb;
            List<List<Double>> xPerCondition = new ArrayList<>();
            for (int c = 0; c < varSize; c++) {
                List<Double> xc = (c == 0 || !independentX) ? xValues : xValuesSampler.sample();
                if (random.nextDouble() < xTruncateProb) {
                    xc = truncateRange(xc, xTruncateMinFraction);
                }
                xPerCondition.add(xc);
            }

            List<Double> constants = sampleConstants(constantSamplers);
            List<List<Double>> dependants = generateDependants(variables, dependantGenerators);

            double[] par = makePar(parameterSamplers, variables);

            // Choose the split once per dataset, so all noise duplicates of a parameter set land
            // in the same split (otherwise validation would contain near-copies of training data)
            if (shardBuilders.size() > 1) {
                double r = random.nextDouble();
                String split = r < testFraction ? "test"
                             : r < testFraction + validationFraction ? "validation" : "train";
                shardBuilder = shardBuilders.get(split);
            } else if (shardBuilders.size() == 1) {
                shardBuilder = shardBuilders.values().iterator().next();
            }

            double[][][] x = makeX(xPerCondition, variables, constants, dependants);
            List<List<Double>> profiles = makeProfiles(cls, par, map, x);

            // Some parameter sets give non-finite values (e.g. R1rho = -ln(projection)/delay when the
            // projection is <= 0). Skip them and draw a new parameter set, so no NaN reaches the data.
            if (!allFinite(profiles)) {
                nonFiniteSkipped++;
                if (nonFiniteSkipped > 10L * Math.max(1, nDatasets)) {
                    throw new RuntimeException("more than 10x n_datasets parameter sets gave non-finite profiles; "
                        + "check the parameter ranges and the equation");
                }
                n--;
                continue;
            }

            for (int p = 0; p < nNoiseDuplicates; p++) {
                List<List<Double>> sigmas = new ArrayList<>();   // noise sd per point, per profile
                List<List<Double>> noise = makeNoise(experimentInfo, profiles, sigmas);
                List<List<Double>> profilesNoisy = sumTwoDLists(profiles, noise);

                // >>> NPZ SHARD OUTPUT >>>
                if (shardBuilder != null) {
                    addToShard(xPerCondition, profilesNoisy, sigmas, variables, dependants, constants,
                               variableSampler, dependantGenerators, constantSamplers,
                               parameterSamplers, par, condFeatureNames);
                }
                if (npzOnly) {
                    printMilestoneMessage(n, p);
                    continue;
                }
                // <<<

                List<List<Double>> profilesInterpolated = makeProfilesInterpolated(profilesNoisy, xValues);

                profileList.add(profiles);
                profileNoisyList.add(profilesNoisy);
                profileInterpolatedList.add(profilesInterpolated);

                xValueList.add(xValues);
                variableList.add(variables);

                appendToListOfDataLists(dependantLists, dependants);
                appendToListOfDataLists(parameterLists, par);
                appendToListOfDataLists(constantLists, constants);
                printMilestoneMessage(n, p);
            }
        }

        for (NpzShardBuilder builder : shardBuilders.values()) {
            builder.flush();
        }
        if (nonFiniteSkipped > 0) {
            System.out.println(String.format("[%s - %s]: skipped %d parameter sets with non-finite profiles",
                currentExperimentName, currentEnumName, nonFiniteSkipped));
        }

        printCompleteMessage();

        return bundleData(
            parameterLists,
            constantLists,
            variableList,
            dependantLists,
            xValueList,
            profileList,
            profileNoisyList,
            profileInterpolatedList);
    }

    void printMilestoneMessage(int n, int p) {
        int datasetNumber = n * nNoiseDuplicates + p;
        if ((datasetNumber + 1) % 10000 == 0 && (datasetNumber + 1) != nDatasets * nNoiseDuplicates) {
            System.out.println(
                String.format(
                    "[%s - %s]: %d/%d datasets created",
                    currentExperimentName,
                    currentEnumName,
                    datasetNumber + 1,
                    nDatasets * nNoiseDuplicates
                )
            );
        }
    }

    void printCompleteMessage() {
        System.out.println(
            String.format(
                "[%s - %s]: Finished making %d datasets",
                currentExperimentName,
                currentEnumName,
                nDatasets * nNoiseDuplicates
            )
        );
    }

    private Sampler getXValuesSampler(JsonNode experimentInfo) {
        return fetchSampler(experimentInfo.get("x_values"));
    }

    private Sampler getVariableSampler(JsonNode experimentInfo) {
        return fetchSampler(experimentInfo.get("variable"));
    }

    private List<DependantGenerator> getDependantGenerators(JsonNode experimentInfo) {
        JsonNode dependantInfo = experimentInfo.get("variable").get("dependants");
        if (dependantInfo == null) {
            return null;
        }

        Iterator<JsonNode> dependantIterator = dependantInfo.elements();
        List<DependantGenerator> dependantGenerators = new ArrayList<DependantGenerator>();

        while (dependantIterator.hasNext()) {
            dependantGenerators.add(fetchDependantGenerator(dependantIterator.next()));
        }

        return dependantGenerators;
    }

    private DependantGenerator fetchDependantGenerator(JsonNode dependantInfo) {
        DependantGenerator generator = null;

        String name = dependantInfo.get("name").asText();
        String generatorType = dependantInfo.get("relation").asText();

        switch (generatorType) {
            case "Multiply":
                Sampler sampler = fetchSampler(dependantInfo);
                generator = new Multiplier(name, sampler);
                break;

            default: throw new RuntimeException("Unknown dependant specification");
        }

        return generator;
    }

    private List<Sampler> getConstantSamplers(JsonNode experimentInfo) {
        List<JsonNode> constantInfoList = objectMapper.convertValue(
            experimentInfo.get("constants"),
            new TypeReference<ArrayList<JsonNode>>() { }
        );

        List<Sampler> constantSamplers = new ArrayList<>();
        for (JsonNode constantInfo : constantInfoList) {
            constantSamplers.add(fetchSampler(constantInfo));
        }
        return constantSamplers;
    }

    private List<Sampler> getParameterSamplers(JsonNode experimentInfo) {
        Iterator<JsonNode> parameterIterator = experimentInfo.get("enums").get(currentEnumName).elements();
        List<Sampler> parameterSamplers = new ArrayList<>();

        while (parameterIterator.hasNext()) {
            JsonNode parameterInfo = parameterIterator.next();
            String parameterName = parameterInfo.get(0).asText();
            double parameterMin = parameterInfo.get(1).asDouble();
            double parameterMax = parameterInfo.get(2).asDouble();
            // Optional extra elements after [name, min, max]:
            //   "log"                 sample uniformly in ln(value) instead of in value
            //   "relative_to:NAME"    the sampled value is a factor: parameter = factor * NAME, where NAME
            //                         is an earlier parameter in the list (e.g. R1B relative to R1A)
            boolean logUniform = false;
            String relative = null;
            for (int e = 3; e < parameterInfo.size(); e++) {
                String opt = parameterInfo.get(e).asText();
                if (opt.equalsIgnoreCase("log")) {
                    logUniform = true;
                } else if (opt.startsWith("relative_to:")) {
                    relative = opt.substring("relative_to:".length()).trim();
                } else {
                    throw new RuntimeException("unknown option '" + opt + "' for parameter " + parameterName);
                }
            }
            if (logUniform) {
                if (parameterMin <= 0.0) {
                    throw new RuntimeException("log-uniform parameter " + parameterName + " needs min > 0");
                }
                Sampler sampler = new RandomDoubleSampler(
                    parameterName, Math.log(parameterMin), Math.log(parameterMax), 1, 1);
                logUniformSamplers.add(sampler);
                parameterSamplers.add(sampler);
            } else {
                parameterSamplers.add(new RandomDoubleSampler(parameterName, parameterMin, parameterMax, 1, 1));
            }
            if (relative != null) {
                relativeTo.put(parameterSamplers.get(parameterSamplers.size() - 1), relative);
            }
        }

        return parameterSamplers;
    }

    private void setVarSize(Sampler variableSampler) {
        varSize = variableSampler.sample().size();
    }

    private int isRelaxationRateSampler(Sampler parameterSampler) {
        if (R1Matcher.matcher(parameterSampler.name).matches()) {
            return 1;
        } else if (R2Matcher.matcher(parameterSampler.name).matches()) {
            return 2;
        } else {
            return 0;
        }
    }

    private void setParSize(List<Sampler> parameterSamplers) {
        parSize = 0;
        for (Sampler parameterSampler : parameterSamplers) {
            // If the sampler is for a relaxation rate we need one parameter per profile.
            // Otherwise, the parameter is global across profiles.
            parSize += (isRelaxationRateSampler(parameterSampler) > 0) ? varSize : 1;
        }
    }

    private void setDepSize(List<DependantGenerator> dependantGenerators) {
        depSize = dependantGenerators != null ? dependantGenerators.size() : 0;
    }

    private void setXSize(List<Sampler> constantSamplers) {
        // The x-values provided per sample are:
        // 0 --> x-value
        // 1, ... --> dependencies
        // 1 + n(dependencies) --> variable
        // 2 + n(dependencies), ... --> constants
        xSize = 2 + depSize + constantSamplers.size();
    }

    private List<Double> getXValuesInterpolation(JsonNode experimentInfo) {
        return fetchSampler(experimentInfo.get("x_values_interpolation")).sample();
    }

    private List<DataList<Double>> initializeListsFromSamplers(List<Sampler> samplers) {
       List<DataList<Double>> lists = new ArrayList<>();
        for (Sampler sampler : samplers) {
            String name = sampler.getName();
            if (isRelaxationRateSampler(sampler) > 0) {
                String nameTemplate = "%s<%d>";
                for (int i = 1; i <= varSize; i++) {
                    lists.add(new DataList<Double>(String.format(nameTemplate, name, i)));
                }
            } else {
                lists.add(new DataList<Double>(name));
            }
        }
        return lists;
    }

    private List<DataList<List<Double>>> initializeListsFromGenerators(List<DependantGenerator> generators) {
       List<DataList<List<Double>>> lists = new ArrayList<>();
        if (generators == null) {   // experiments without dependants (getDependantGenerators returns null)
            return lists;
        }
        for (DependantGenerator generator : generators) {
            String name = generator.getName();
            lists.add(new DataList<List<Double>>(name));
        }
        return lists;
    }

    private List<Double> sampleConstants(List<Sampler> constantSamplers) {
        List<Double> constants = new ArrayList<>();
        for (Sampler constantSampler : constantSamplers) {
            constants.add(constantSampler.sample().get(0));
        }
        return constants;
    }

    private List<List<Double>> generateDependants(List<Double> variables, List<DependantGenerator> dependantGenerators) {
        if (dependantGenerators == null) {
            return null;
        }
        List<List<Double>> dependants = new ArrayList<>();
        for (DependantGenerator dependantGenerator : dependantGenerators) {
            dependantGenerator.updateState();
            List<Double> dependantList = new ArrayList<>();
            for (double variable : variables) {
                dependantList.add(dependantGenerator.fetch(variable));
            }
            dependants.add(dependantList);
        }

        return dependants;
    }

    private int[][] makeMaps(List<Sampler> parameterSamplers) {
        int[][] maps = new int[varSize][parameterSamplers.size()];
        List<int[]> indices = new ArrayList<>();
        int idx = 0;
        for (Sampler parameterSampler : parameterSamplers) {
            int[] array;
            if (isRelaxationRateSampler(parameterSampler) > 0) {
                array = IntStream.range(idx, idx + varSize).toArray();
                idx += varSize;
            } else {
                array = new int[]{idx++};
            }
            indices.add(array);
        }
        for (int i = 0; i < varSize; i++) {
            for (int j = 0; j < indices.size(); j++) {
                int[] idxs = indices.get(j);
                maps[i][j] = idxs[i % idxs.length];
            }
        }

        return maps;
    }

    private static boolean allFinite(List<List<Double>> profiles) {
        for (List<Double> profile : profiles) {
            for (double v : profile) {
                if (!Double.isFinite(v)) {
                    return false;
                }
            }
        }
        return true;
    }

    /** A random contiguous run (in x order) holding at least minFraction of the points (min 4). */
    private List<Double> truncateRange(List<Double> xs, double minFraction) {
        List<Double> sorted = new ArrayList<>(xs);
        Collections.sort(sorted);
        int n = sorted.size();
        int minKeep = Math.min(n, Math.max(4, (int) Math.ceil(minFraction * n)));
        int keep = minKeep + random.nextInt(n - minKeep + 1);
        int start = random.nextInt(n - keep + 1);
        return new ArrayList<>(sorted.subList(start, start + keep));
    }

    /** One value from a parameter sampler; log-uniform samplers draw ln(value), so exponentiate. */
    private double sampleParameter(Sampler sampler) {
        double v = sampler.sample().get(0);
        return logUniformSamplers.contains(sampler) ? Math.exp(v) : v;
    }

    /** The fast/slow regime rejection loops never end if the threshold lies outside the sampling range. */
    private void checkRejectionTries(int tries, Sampler sampler, double thold) {
        if (tries > 1_000_000) {
            throw new RuntimeException(String.format(
                "[%s] could not sample %s on the required side of %.4g; check its range against kEx and B0",
                currentEnumName, sampler.getName(), thold));
        }
    }

    private double[] makePar(List<Sampler> parameterSamplers, List<Double> variables) {
        double[] par = new double[parSize];
        int idx = 0;
        double kEx = 0.0;
        double pA = 0.0;
        double thold = 0.0;
        double maxVariable = Collections.max(variables);
        Map<String, Double> sampled = new HashMap<>();   // base value of each parameter, by name
        for (Sampler parameterSampler : parameterSamplers) {
            double parameter = sampleParameter(parameterSampler);
            String base = relativeTo.get(parameterSampler);
            if (base != null) {
                Double baseValue = sampled.get(base);
                if (baseValue == null) {
                    throw new RuntimeException(parameterSampler.getName() + " is relative_to " + base
                        + ", which must be an earlier parameter in the list");
                }
                parameter *= baseValue;
            }
            sampled.put(parameterSampler.getName(), parameter);

            // TODO: more elegant solution to this?
            if (idx == 0) {
                kEx = parameter;
            }
            else if (idx == 1) {
                pA = parameter;
            }
            else {
                switch (currentEnumName) {
                    case "CPMGSLOW":
                        if (idx == 2 + variables.size()) {
                            // Ensure slow regime is adhered to
                            // Only accept deltaXPPM when it is greater than:
                            // 5 kEx / 2 pi B0max
                            thold = (5.0 * kEx) / (2.0 * Math.PI * maxVariable);
                            int tries = 0;
                            while (parameter < thold) {
                                parameter = sampleParameter(parameterSampler);
                                checkRejectionTries(++tries, parameterSampler, thold);
                            }
                        }
                        break;

                    case "CPMGFAST":
                        if (idx == 1 + variables.size()) {
                            // Ensure fast regime is adhered to
                            // Only accept deltaPPMmin when it is less than:
                            // 5 kEx / 2 pi B0max
                            // N.B. Factor of 1/2 is for max(sqrt(pa pb))
                            thold = (5.0 * kEx) / (2.0 * Math.PI * maxVariable);
                            int tries = 0;
                            while (parameter > thold) {
                                parameter = sampleParameter(parameterSampler);
                                checkRejectionTries(++tries, parameterSampler, thold);
                            }
                        }
                        break;
                }
            }

            int parameterSamplerType = isRelaxationRateSampler(parameterSampler);
            if (parameterSamplerType == 0) {
                par[idx++] = parameter;
            }
            else {
                double rateScale = (parameterSamplerType == 1)
                                 ? (config.get("R1_scale_factor").asDouble())
                                 : (config.get("R2_scale_factor").asDouble());
                List<Double> rates = ratesVaryWithVariable
                    ? RelaxationRateGenerator.generate(parameter, variables, rateScale)
                    : Collections.nCopies(variables.size(), parameter);
                for (double rate : rates) {
                    par[idx++] = rate;
                }
            }
        }

        return par;
    }

    /** x[condition][point][...]; each condition can have its own x values (jagged array). */
    private double[][][] makeX(
        List<List<Double>> xPerCondition,
        List<Double> variables,
        List<Double> constants,
        List<List<Double>> dependants
    ) {
        double[][][] x = new double[varSize][][];

        for (int varIdx = 0; varIdx < varSize; varIdx++) {
            List<Double> xValues = xPerCondition.get(varIdx);
            int xValSize = xValues.size();
            x[varIdx] = new double[xValSize][xSize];
            double variable = variables.get(varIdx);
            for (int xValIdx = 0; xValIdx < xValSize; xValIdx++) {
                int idx = 0;
                x[varIdx][xValIdx][idx++] = xValues.get(xValIdx);
                if (dependants != null) {
                    for (List<Double> dependantList : dependants) {
                        double dep = dependantList.get(varIdx);
                        x[varIdx][xValIdx][idx++] = dep;
                    }
                }
                x[varIdx][xValIdx][idx++] = variable;
                for (double constant : constants) {
                    x[varIdx][xValIdx][idx++] = constant;
                }
            }
        }

        return x;
    }

    private void appendToListOfDataLists(List<DataList<Double>> lists, double[] data) {
        for (int i = 0; i < data.length; i++) {
            lists.get(i).add(data[i]);
        }
    }

    private <T> void appendToListOfDataLists(List<DataList<T>> lists, List<T> data) {
        for (int i = 0; i < lists.size(); i++) {
            lists.get(i).add(data.get(i));
        }
    }

    private List<List<Double>> makeProfiles(EquationType cls, double[] par, int[][] map, double[][][] x) {
        List<List<Double>> profiles = new ArrayList<>();
        for (int varIdx = 0; varIdx < varSize; varIdx++) {
            List<Double> profile = new ArrayList<>();
            for (int xValueIdx = 0; xValueIdx < x[varIdx].length; xValueIdx++) {
                profile.add(cls.calculate(par, map[varIdx], x[varIdx][xValueIdx], 0));
            }
            profiles.add(profile);
        }
        return profiles;
    }

    private List<List<Double>> makeProfilesInterpolated(List<List<Double>> profiles, List<Double> xValues) {
        if (xValues.equals(xValuesInterpolation)) {
            return profiles;
        }
        List<List<Double>> profilesInterpolated = new ArrayList<>();
        for (List<Double> profile : profiles) {
            profilesInterpolated.add(DataGenerator.getInterpolatedProfile(profile, xValues, xValuesInterpolation));
        }
        return profilesInterpolated;
    }

    private Map<String, Object> bundleData(
        List<DataList<Double>> parameterLists,
        List<DataList<Double>> constantLists,
        DataList<List<Double>> variableList,
        List<DataList<List<Double>>> dependantLists,
        DataList<List<Double>> xValueList,
        DataList<List<List<Double>>> profileList,
        DataList<List<List<Double>>> profileNoisyList,
        DataList<List<List<Double>>> profileInterpolationList
    ) {
        Map<String, Object> data = new HashMap<>();

        List<Map<String, Object>> parameterMapList = new ArrayList<>();
        for (DataList<Double> parameterList : parameterLists) {
            parameterMapList.add(parameterList.asHashMap());
        }

        List<Map<String, Object>> constantMapList = new ArrayList<>();
        for (DataList<Double> constantList : constantLists) {
            constantMapList.add(constantList.asHashMap());
        }

        List<Map<String, Object>> dependantMapList = new ArrayList<>();
        for (DataList<List<Double>> dependantList : dependantLists) {
            dependantMapList.add(dependantList.asHashMap());
        }

        data.put("parameters", parameterMapList);
        data.put("constants", constantMapList);
        data.put("dependants", dependantMapList);
        data.put("variable", variableList.asHashMap());
        data.put("x_values", xValueList.asHashMap());
        data.put("profile", profileList.asHashMap());
        data.put("profile_noisy", profileNoisyList.asHashMap());
        data.put("profile_interpolation", profileInterpolationList.asHashMap());

        return data;
    }


    /**
     * JSON array -> ArrayList<Double>. objectMapper.convertValue(..., ArrayList.class) gives
     * Integers for values written without a decimal point (e.g. 600), which then fail with a
     * ClassCastException where the samplers read them as Double.
     */
    private static ArrayList<Double> doubleList(JsonNode node) {
        ArrayList<Double> out = new ArrayList<>();
        for (JsonNode n : node) {
            out.add(n.asDouble());
        }
        return out;
    }

    private Sampler fetchSampler(JsonNode info) {
        Sampler sampler = null;

        String name = info.get("name").asText();
        JsonNode samplerInfo = info.get("sampling");

        switch (samplerInfo.get("type").asText()) {
            case "RandomDouble":
                sampler = new RandomDoubleSampler(
                    name,
                    samplerInfo.get("minValue").asDouble(),
                    samplerInfo.get("maxValue").asDouble(),
                    samplerInfo.get("minSamples").asInt(),
                    samplerInfo.get("maxSamples").asInt()
                );
                break;

            case "Choice":
                sampler = new RandomChoiceSampler(
                    name,
                    doubleList(samplerInfo.get("options")),
                    samplerInfo.get("minSamples").asInt(),
                    samplerInfo.get("maxSamples").asInt()
                );
                break;

            case "RandomLinspace":
                sampler = new RandomLinspaceSampler(
                    name,
                    samplerInfo.get("minFirst").asDouble(),
                    samplerInfo.get("maxFirst").asDouble(),
                    samplerInfo.get("minLast").asDouble(),
                    samplerInfo.get("maxLast").asDouble(),
                    samplerInfo.get("minSamples").asInt(),
                    samplerInfo.get("maxSamples").asInt()
                );
                break;


            case "RandomLogspace":
                sampler = new RandomLogspaceSampler(
                    name,
                    samplerInfo.get("minFirst").asDouble(),
                    samplerInfo.get("maxFirst").asDouble(),
                    samplerInfo.get("scale").asDouble(),
                    samplerInfo.get("minSamples").asInt(),
                    samplerInfo.get("maxSamples").asInt()
                );
                break;

            case "RandomSegmentedLinspace":
                sampler = new RandomSegmentedLinspaceSampler(
                    name,
                    doubleList(samplerInfo.get("minFirsts")),
                    doubleList(samplerInfo.get("maxFirsts")),
                    doubleList(samplerInfo.get("minLasts")),
                    doubleList(samplerInfo.get("maxLasts")),
                    objectMapper.convertValue(samplerInfo.get("minSampless"), ArrayList.class),
                    objectMapper.convertValue(samplerInfo.get("maxSampless"), ArrayList.class)
                );
                break;

            case "Explicit":
                sampler = new ExplicitSampler(
                    name,
                    doubleList(samplerInfo.get("value"))
                );
                break;

            default: throw new RuntimeException("Unrecognised sampler.");
        }

        return sampler;
    }

    private EquationType fetchEquationClass() {
        EquationType cls = null;

        switch (currentExperimentName) {
            case "CPMGEquation":
                switch (currentEnumName) {
                    case "CPMGMQ": cls = CPMGEquation.CPMGMQ; break;
                    case "CPMGFAST": cls = CPMGEquation.CPMGFAST; break;
                    case "CPMGSLOW": cls = CPMGEquation.CPMGSLOW; break;
                }
                break;

            case "CESTEquation":
                switch (currentEnumName) {
                    case "EXACT0": cls = CESTEquation.EXACT0; break;
                }
                break;
            case "R1rhoEquation":
                switch (currentEnumName) {
                    case "EXACT0": cls = R1RhoEquation.EXACT0; break;
                }
                break;
        }

        if (cls == null) {
            // Any other experiment: look the enum up by name, e.g. "R1RhoEquation" / "R1RHOEXACT"
            // -> org.comdnmr.eqnfit.R1RhoEquation.R1RHOEXACT
            cls = lookupEquation(currentExperimentName, currentEnumName);
        }

        if (cls == null) {
            throw new RuntimeException("Unrecognised model: " + currentExperimentName + " / " + currentEnumName);
        }

        return cls;
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    private static EquationType lookupEquation(String className, String enumName) {
        try {
            Class<?> c = Class.forName("org.comdnmr.eqnfit." + className);
            if (c.isEnum() && EquationType.class.isAssignableFrom(c)) {
                return (EquationType) Enum.valueOf((Class<? extends Enum>) c, enumName);
            }
        } catch (ClassNotFoundException | IllegalArgumentException e) {
            // fall through: caller reports the unrecognised model
        }
        return null;
    }

    /**
     * Gaussian noise with a per-point standard deviation. For each profile a base
     * variance is drawn from [variance_min, variance_max]; then for each point
     *
     *   sigma_i = ( sqrt(variance) * exp(N(0, noise_point_lognormal_sd))
     *               + relative * |y_i| )  *  (outlier ? noise_outlier_factor : 1)
     *
     * with relative drawn per profile from [0, noise_relative_max] and outliers
     * occurring with probability noise_outlier_prob. All options default to 0 / 1,
     * which gives the original behaviour (one sigma per profile).
     * The sigma used for each point is appended to sigmaOut (one list per profile).
     */
    private List<List<Double>> makeNoise(JsonNode experimentInfo, List<List<Double>> profiles,
                                         List<List<Double>> sigmaOut) {
        double maxVariance = experimentInfo.get("variance_max").asDouble();
        double minVariance = experimentInfo.path("variance_min").asDouble(0.0);
        double pointLogSd = experimentInfo.path("noise_point_lognormal_sd").asDouble(0.0);
        double relativeMax = experimentInfo.path("noise_relative_max").asDouble(0.0);
        double outlierProb = experimentInfo.path("noise_outlier_prob").asDouble(0.0);
        double outlierFactor = experimentInfo.path("noise_outlier_factor").asDouble(1.0);

        List<List<Double>> noises = new ArrayList<>();
        for (int i = 0; i < varSize; i++) {
            List<Double> profile = profiles.get(i);
            double base = Math.sqrt(minVariance + (maxVariance - minVariance) * random.nextDouble());
            double relative = relativeMax * random.nextDouble();
            List<Double> sigmas = new ArrayList<>();
            List<Double> noise = new ArrayList<>();
            for (double y : profile) {
                double sigma = base * Math.exp(pointLogSd * standardNormal.sample())
                             + relative * Math.abs(y);
                if (random.nextDouble() < outlierProb) {
                    sigma *= outlierFactor;
                }
                sigmas.add(sigma);
                noise.add(sigma * standardNormal.sample());
            }
            sigmaOut.add(sigmas);
            noises.add(noise);
        }
        return noises;
    }

    // >>> NPZ SHARD OUTPUT >>>

    private static List<String> jsonStringList(JsonNode node) {
        List<String> out = new ArrayList<>();
        if (node != null) {
            for (JsonNode n : node) {
                out.add(n.asText());
            }
        }
        return out;
    }

    private NpzShardBuilder makeShardBuilder(List<Sampler> parameterSamplers, List<String> condFeatureNames,
                                             String split) {
        Map<String, String> sub = new HashMap<>();
        sub.put("root_dir", config.get("root_dir").asText());
        sub.put("experiment", currentExperimentName);
        sub.put("enum", currentEnumName);
        sub.put("split", split);
        String outDir = StringSubstitutor.replace(npzConfig.get("out_dir").asText(), sub, "{", "}");

        // name used for the target keys (<model>__shared ...); must match a model name in the network spec
        String modelName = npzConfig.path("model_names").path(currentEnumName).asText(currentEnumName);
        List<String> generatingModels = jsonStringList(npzConfig.get("generating_models"));
        int genModelIndex = generatingModels.indexOf(currentEnumName);   // -1 if not listed

        List<String> sharedNames = new ArrayList<>();
        List<String> perCondNames = new ArrayList<>();
        for (Sampler s : parameterSamplers) {
            if (isRelaxationRateSampler(s) > 0) {
                perCondNames.add(s.getName());
            } else {
                sharedNames.add(s.getName());
            }
        }

        String prefix = currentEnumName;
        if (npzConfig.has("file_tag")) {
            prefix += "_" + npzConfig.get("file_tag").asText();
        }

        NpzShardBuilder builder = new NpzShardBuilder(
            new File(outDir),
            prefix,
            npzConfig.path("samples_per_shard").asInt(20000),
            npzConfig.get("max_conditions").asInt(),
            npzConfig.get("max_points").asInt(),
            condFeatureNames.size(),
            modelName,
            genModelIndex,
            sharedNames.size(),
            perCondNames.size());
        builder.writeManifest(condFeatureNames, sharedNames, perCondNames, generatingModels);
        return builder;
    }

    /**
     * Value of one condition feature for condition c. A feature name can be:
     *   - the variable's name (e.g. the B0 sampler)        -> value for this condition
     *   - a dependant's name (e.g. the heteronucleus field) -> value for this condition
     *   - a constant's name (e.g. tau / Trelax)             -> value for this dataset
     *   - "exp_" + enum name                                -> 1 for that enum, else 0
     *   - a key in npz.fixed_features.<enum>                -> that fixed value (nucleus one-hot, ...)
     *   - anything else                                     -> 0
     */
    private double condFeatureValue(String name, int c, List<Double> variables, List<List<Double>> dependants,
                                    List<Double> constants, Sampler variableSampler,
                                    List<DependantGenerator> dependantGenerators, List<Sampler> constantSamplers) {
        if (name.equals(variableSampler.getName())) {
            return variables.get(c);
        }
        if (dependantGenerators != null) {
            for (int k = 0; k < dependantGenerators.size(); k++) {
                if (name.equals(dependantGenerators.get(k).getName())) {
                    return dependants.get(k).get(c);
                }
            }
        }
        for (int k = 0; k < constantSamplers.size(); k++) {
            if (name.equals(constantSamplers.get(k).getName())) {
                return constants.get(k);
            }
        }
        if (name.equals("exp_" + currentEnumName)) {
            return 1.0;
        }
        JsonNode fixed = npzConfig.path("fixed_features").path(currentEnumName).get(name);
        if (fixed != null) {
            return fixed.asDouble();
        }
        return 0.0;
    }

    private void addToShard(List<List<Double>> xPerCondition, List<List<Double>> profilesNoisy,
                            List<List<Double>> sigmas,
                            List<Double> variables, List<List<Double>> dependants, List<Double> constants,
                            Sampler variableSampler, List<DependantGenerator> dependantGenerators,
                            List<Sampler> constantSamplers, List<Sampler> parameterSamplers,
                            double[] par, List<String> condFeatureNames) {
        int nc = profilesNoisy.size();
        double[][] cf = new double[nc][condFeatureNames.size()];
        for (int c = 0; c < nc; c++) {
            for (int f = 0; f < condFeatureNames.size(); f++) {
                cf[c][f] = condFeatureValue(condFeatureNames.get(f), c, variables, dependants, constants,
                                            variableSampler, dependantGenerators, constantSamplers);
            }
        }

        // split par (same layout as makePar): relaxation-rate samplers give one value per
        // condition (per-condition params), all others one global value (shared params)
        int nShared = 0, nPerCond = 0;
        for (Sampler s : parameterSamplers) {
            if (isRelaxationRateSampler(s) > 0) nPerCond++; else nShared++;
        }
        double[] shared = new double[nShared];
        double[][] perCond = new double[nc][nPerCond];
        int idx = 0, si = 0, qi = 0;
        for (Sampler s : parameterSamplers) {
            if (isRelaxationRateSampler(s) > 0) {
                for (int c = 0; c < varSize; c++) {
                    perCond[c][qi] = par[idx++];
                }
                qi++;
            } else {
                shared[si++] = par[idx++];
            }
        }

        shardBuilder.add(xPerCondition, profilesNoisy, sigmas, cf, shared, perCond);
    }
    // <<<

    private List<Double> sampleAWGN(double variance, int nValues) {
        NormalDistribution sampler = new NormalDistribution(0.0, Math.sqrt(variance));
        List<Double> noise = new ArrayList<>();
        for (int i = 0; i < nValues; i++) {
            noise.add(sampler.sample());
        }
        return noise;
    }

    private List<List<Double>> sumTwoDLists(List<List<Double>> l1, List<List<Double>> l2) {
        List<List<Double>> sum = new ArrayList<>();
        for (Map.Entry<List<Double>, List<Double>> vecPair : zipLists(l1, l2)) {
            List<Double> vec1 = vecPair.getKey();
            List<Double> vec2 = vecPair.getValue();
            List<Double> vecSum = new ArrayList<>();
            for (Map.Entry<Double, Double> valPair : zipLists(vec1, vec2)) {
                double val1 = valPair.getKey();
                double val2 = valPair.getValue();
                vecSum.add(val1 + val2);
            }
            sum.add(vecSum);
        }
        return sum;
    }

    private static <A, B> List<Map.Entry<A, B>> zipLists(List<A> l1, List<B> l2) {
        return IntStream.range(0, Math.min(l1.size(), l2.size()))
            .mapToObj(i -> Map.entry(l1.get(i), l2.get(i)))
            .collect(Collectors.toList());
    }

    private Integer interpolationSize() {
        if (currentExperimentName == null) {
            return null;
        }
        return xValuesInterpolation.size();
    }

}

class RelaxationRateGenerator {

    static List<Double> generate(double baseRate, List<Double> variable, double maxMultiplier) {
        double minVariable = variable.get(0);
        double currMax = baseRate;
        RandomDoubleSampler sampler = new RandomDoubleSampler(0.0, maxMultiplier, 1, 1);
        List<Double> rates = new ArrayList<>();
        rates.add(baseRate);
        int i = 1;
        while (i < variable.size()) {
            // Same field as the previous condition: same rate. Without this the loop never
            // ends, because the candidate can't exceed currMax. (Variables are sorted ascending
            // by the caller, so every other field is higher than the one before.)
            if (variable.get(i).equals(variable.get(i - 1))) {
                rates.add(rates.get(i - 1));
                i++;
                continue;
            }
            double scale = (variable.get(i) - minVariable) / minVariable;
            double randomMultiplier = sampler.sampleUnwrapped();

            // Ensure that rate for higher fields is always larger.
            // This is at least the case for R2... may have to rethink this for R1.
            double candidate = baseRate + randomMultiplier * scale;
            if (candidate > currMax) {
                currMax = candidate;
                rates.add(candidate);
                i++;
            }
        }
        return rates;
    }
}

