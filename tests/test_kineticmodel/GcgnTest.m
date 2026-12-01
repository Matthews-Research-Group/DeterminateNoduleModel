classdef GcgnTest < BaseTest
    methods (Test)
        function testGcgnMatchesManualFormula(testCase)
            [~, ~, Fs] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            v = Fs';

            CO2fluxout = v(15) + v(12) + v(30) + v(31) + ...
                         v(24).*4 + v(33).*4 + v(35).*4 + v(61).*2 + v(67);
            CO2fluxin = v(54) + v(22);
            expected = 12 * (CO2fluxout - CO2fluxin) / (14 * 4 * v(68));

            testCase.verifyEqual(gcgn(v), expected, 'RelTol', 1e-12);
        end

        function testGcgnInExpectedRange(testCase)
            [~, ~, Fs] = nodrunSimulation(testCase.Vmax0, testCase.tspan, testCase.x0, testCase.options);
            g = gcgn(Fs');
            testCase.verifyGreaterThan(g, 2);
            testCase.verifyLessThan(g, 8);
        end
    end
end
