classdef FluxConsistencyTest < BaseTest
    methods (Test)
        function testNoduleMassBalanceAtSteadyState(testCase)
            [~, X, Fs] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            dX = nodModel_ODE(testCase.tspan(end), X(end,:), testCase.Vmax0);
            testCase.verifyLessThan(max(abs(dX)), 1e-4);
        end
        
        function testStoichiometrySanity(testCase)
            [~, X, Fs] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            gCgN = gcgn(Fs');
            testCase.verifyGreaterThan(gCgN, 0);
            testCase.verifyGreaterThan(Fs(68), 0);
            testCase.verifyGreaterThan(Fs(37), 0);
        end
        
        function testAllReactionsFinite(testCase)
            [~, X, Fs] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            testCase.verifyTrue(all(isfinite(Fs)));
            testCase.verifyTrue(~any(isnan(Fs)));
        end
    end
end
