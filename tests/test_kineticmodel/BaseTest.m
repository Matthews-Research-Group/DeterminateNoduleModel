classdef BaseTest < matlab.unittest.TestCase
    properties
        m_names
        r_names
        x0
        tspan
        options
        Vmax0
    end

    methods (TestClassSetup)
        function setupPaths(testCase)
            here = fileparts(mfilename('fullpath'));
            repo_root = fullfile(here, '..', '..');
            addpath(fullfile(repo_root, 'kineticmodel'));
            addpath(fullfile(repo_root, 'reproduce'));
        end
    end

    methods (TestMethodSetup)
        function setupModel(testCase)
            [testCase.m_names, testCase.r_names, testCase.x0, testCase.tspan, testCase.options] = Parameter_settings();
            testCase.Vmax0 = Vmaxvalues();
        end
    end
end
