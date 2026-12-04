function results = run_tests(varargin)
%RUN_TESTS Run the kinetic model integration and unit tests.
%
%   results = run_tests()
%   results = run_tests('Verbosity', 2)
%
%   Runs all tests under tests/test_kineticmodel using the MATLAB
%   unit test framework and prints a summary table.

    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here, '..', 'kineticmodel'));
    addpath(fullfile(here, 'test_kineticmodel'));

    suite = matlab.unittest.TestSuite.fromFolder(...
        fullfile(here, 'test_kineticmodel'));

    runner = matlab.unittest.TestRunner.withTextOutput(varargin{:});
    results = runner.run(suite);

    disp(table(results));
end
