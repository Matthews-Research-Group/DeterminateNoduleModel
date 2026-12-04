classdef IntegrationTest < BaseTest
    properties
        data_dir
    end

    methods (TestClassSetup)
        function setupDataDir(testCase)
            here = fileparts(mfilename('fullpath'));
            testCase.data_dir = fullfile(here, '..', '..', 'data');
        end
    end

    methods (Test)
        function testReproduceFigure8ControlRun(testCase)
            % Reproduces the "control results" block of Main_figures.m Figure 8:
            % rebuild a Vmax struct from newVmax_stats_table column 4 (Median)
            % loaded from data/alldata.mat, then simulate and evaluate fitness.
            S = load(fullfile(testCase.data_dir, 'alldata.mat'));

            x1_Vmax_repre = S.newVmax_stats_table{:, 4};
            fieldNames = fieldnames(S.Vmax);
            met_names = S.newVmax_stats_table{:, 1};

            Vmax1 = S.Vmax;
            for i = 1:length(met_names)
                idx = find(strcmp(met_names{i}, fieldNames));
                if ~isempty(idx)
                    Vmax1.(fieldNames{idx}) = x1_Vmax_repre(i);
                end
            end

            [T1, X1, FLUXss1] = nodrunSimulation(Vmax1, S.tspan, S.x0, S.options);
            gCgN = gcgn(FLUXss1');
            Nfix = FLUXss1(end) * 4;

            testCase.verifyEqual(T1(end), S.tspan(end), 'AbsTol', 1e-10);
            testCase.verifyTrue(all(isfinite(X1(end,:))));
            testCase.verifyTrue(all(isfinite(FLUXss1)));
            testCase.verifyLessThanOrEqual(abs(gCgN - 4.166942), 0.05);
            testCase.verifyLessThanOrEqual(abs(Nfix - 1.135005), 0.05);
        end

        function testParameterPerturbationConsistency(testCase)
            Vmax_mod = testCase.Vmax0;
            Vmax_mod.PYK = Vmax_mod.PYK * 2;
            [~, X_mod, Fs_mod] = nodrunSimulation(Vmax_mod, testCase.tspan, testCase.x0, testCase.options);
            testCase.verifyGreaterThan(min(X_mod(end,:)), -1e-6);
            testCase.verifyTrue(all(isfinite(X_mod(end,:))));
            testCase.verifyTrue(all(isfinite(Fs_mod)));
        end
    end
end
