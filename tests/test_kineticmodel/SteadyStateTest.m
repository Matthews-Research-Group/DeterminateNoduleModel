classdef SteadyStateTest < BaseTest
    methods (Test)
        function testDefaultSimulationReachesSteadyState(testCase)
            [T, X, Fs] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            testCase.verifyEqual(T(end), testCase.tspan(end), 'AbsTol', 1e-10);
            slope_last100 = nodModel_ODE(T(end-100), X(end-100,:), testCase.Vmax0);
            slope_end = nodModel_ODE(T(end), X(end,:), testCase.Vmax0);
            max_slope_change = max(abs((slope_end - slope_last100) / 100));
            testCase.verifyLessThan(max_slope_change, 1e-4, 'Steady state not reached');
        end
        
        function testMetaboliteConcentrationsPositive(testCase)
            [~, X, ~] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            testCase.verifyGreaterThan(min(X(end,:)), -1e-8, 'Negative metabolite concentrations');
        end
        
        function testFluxesReasonable(testCase)
            [~, ~, Fs] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            testCase.verifyGreaterThan(Fs(37), 0.5, 'N fixation rate too low');
            testCase.verifyLessThan(Fs(37), 10, 'N fixation rate too high');
            testCase.verifyGreaterThan(Fs(68), 0.01, 'ALTN export too low');
        end
        
        function testGcgnValue(testCase)
            [~, ~, Fs] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            g = gcgn(Fs');
            testCase.verifyGreaterThan(g, 2, 'gC/gN below lower bound');
            testCase.verifyLessThan(g, 20, 'gC/gN above expected range');
        end
    end
end
