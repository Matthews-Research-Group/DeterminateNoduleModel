classdef BatchSamplingTest < matlab.unittest.TestCase
    % Checks the kinetic model reproduces reference results captured from a
    % single LHS batch of reproduce/initial_sampling/explore_params_initial.m
    % and reproduce/constrained_sampling/explore_params.m.
    %
    % Reference fixtures live in tests/test_kineticmodel/data and are produced
    % by generate_batch_data.m. Because the model is deterministic, re-running
    % the stored parameter vectors must reproduce the stored steady-state
    % concentrations, slopes and fluxes exactly.

    properties (TestParameter)
        % Which sampling mode to exercise (drives the fixture file name).
        mode = {'initial', 'constrained'};
    end

    properties
        repo_root
    end

    % Loaded once for all tests, indexed by mode.
    properties (Access = private)
        data_initial
        data_constrained
        x0
        tspan
        options
    end

    methods (TestClassSetup)
        function loadFixtures(testCase)
            here = fileparts(mfilename('fullpath'));
            testCase.repo_root = fullfile(here, '..', '..');

            addpath(fullfile(testCase.repo_root, 'kineticmodel'));
            addpath(fullfile(here, 'data'));

            data_dir = fullfile(here, 'data');
            Si = load(fullfile(data_dir, 'initial_sampling_batch.mat'));
            Sc = load(fullfile(data_dir, 'constrained_sampling_batch.mat'));

            testCase.data_initial = pack(Si, 'results_initial', 'meta_initial');
            testCase.data_constrained = pack(Sc, 'results_constrained', 'meta_constrained');

            [~, ~, x0, tspan, options] = Parameter_settings();
            options.Stats = 'off';
            testCase.x0 = x0;
            testCase.tspan = tspan;
            testCase.options = options;
        end
    end

    methods (Test)
        function testStoredParametersAreFinite(testCase, mode)
            d = testCase.dataFor(mode);
            testCase.assertNotEmpty(d.results, 'No stored samples in fixture.');
            for k = 1:numel(d.results)
                v = d.results(k).Vmax;
                testCase.verifyTrue(all(isfinite(v)), ...
                    sprintf('Non-finite parameter in sample %d', k));
                testCase.verifyTrue(all(v > 0), ...
                    sprintf('Non-positive parameter in sample %d', k));
            end
        end

        function testInitialSamplingParametersWithinRange(testCase)
            d = testCase.dataFor('initial');
            % explore_params_initial.m samples every Vmax log-uniformly in [1, 1000].
            for k = 1:numel(d.results)
                v = d.results(k).Vmax;
                testCase.verifyGreaterThanOrEqual(min(v), 1, ...
                    sprintf('Sample %d below lower range', k));
                testCase.verifyLessThanOrEqual(max(v), 1000, ...
                    sprintf('Sample %d above upper range', k));
            end
        end

        function testConstrainedSamplingSharesTktEnzyme(testCase)
            d = testCase.dataFor('constrained');
            pn = d.meta.param_names;
            i1 = find(strcmp(pn, 'TKT1'), 1);
            i2 = find(strcmp(pn, 'TKT2'), 1);

            % explore_params.m derives both TKT Vmax from one enzyme draw via
            % fixed kcat values, so their ratio is constant.
            expected_ratio = d.meta.Kcat_TKT1 / d.meta.Kcat_TKT2;
            for k = 1:numel(d.results)
                v = d.results(k).Vmax;
                ratio = v(i1) / v(i2);
                testCase.verifyEqual(ratio, expected_ratio, 'RelTol', 1e-12, ...
                    sprintf('Sample %d breaks shared-TKT enzyme relation', k));
            end
        end

        function testSimulationReproducesStoredResults(testCase, mode)
            d = testCase.dataFor(mode);
            pn = d.meta.param_names;
            Vmax = testCase.baselineVmax();

            for k = 1:numel(d.results)
                params = buildParams(Vmax, pn, d.results(k).Vmax);

                [~, X, FLUXss] = nodrunSimulation(params, testCase.tspan, ...
                    testCase.x0, testCase.options);
                Xss = X(end, :);
                slope = nodModel_ODE(testCase.tspan(end), X(end, :), params)';

                testCase.verifyEqual(Xss, d.results(k).Xss, 'AbsTol', 1e-3, 'RelTol', 1e-3, ...
                    sprintf('%s sample %d: steady-state concentrations differ', mode, k));
                testCase.verifyEqual(FLUXss(:), d.results(k).FLUXss(:), 'AbsTol', 1e-3, 'RelTol', 1e-3, ...
                    sprintf('%s sample %d: fluxes differ', mode, k));
                testCase.verifyEqual(slope(:), d.results(k).Slope(:), 'AbsTol', 1e-3, 'RelTol', 1e-3, ...
                    sprintf('%s sample %d: slopes differ', mode, k));
            end
        end

        function testStoredResultsReachTmax(testCase, mode)
            d = testCase.dataFor(mode);
            for k = 1:numel(d.results)
                testCase.verifyEqual(d.results(k).t_end, testCase.tspan(end), ...
                    'AbsTol', 1e-12, ...
                    sprintf('%s sample %d did not run to tmax', mode, k));
            end
        end
    end

    methods (Access = private)
        function d = dataFor(testCase, mode)
            switch mode
                case 'initial'
                    d = testCase.data_initial;
                case 'constrained'
                    d = testCase.data_constrained;
                otherwise
                    error('Unknown mode: %s', mode);
            end
        end

        function V = baselineVmax(~)
            V = Vmaxvalues();
        end
    end
end

% ---------------------------------------------------------------------
function d = pack(S, results_name, meta_name)
    d = struct();
    d.results = S.(results_name);
    d.meta = S.(meta_name);
end

% ---------------------------------------------------------------------
function params = buildParams(Vmax, param_names, values)
    params = Vmax;
    for j = 1:numel(param_names)
        params.(param_names{j}) = values(j);
    end
end
