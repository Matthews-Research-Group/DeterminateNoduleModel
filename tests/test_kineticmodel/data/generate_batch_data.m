function generate_batch_data(varargin)
%GENERATE_BATCH_DATA Build reference test data for a single LHS batch.
%
%   generate_batch_data()
%   generate_batch_data('num_samples', 50, 'batch_size', 10, ...
%                       'num_to_store', 4, 'max_scan', 20)
%
%   Optional name-value pairs (defaults match explore_params*.m):
%       'seed', 'num_samples', 'batch_size', 'batch_index',
%       'num_to_store', 'max_scan'.
%
%   Recreates one batch (batch 1, samples 1..batch_size) of the parameter
%   sampling performed by:
%       reproduce/initial_sampling/explore_params_initial.m
%       reproduce/constrained_sampling/explore_params.m
%   and stores a small subset of the batch simulation results as reference
%   data under tests/test_kineticmodel/data.
%
%   Note on convergence: the scripts only persist samples whose steady-state
%   slope satisfies max|dx/dt| < 4e-6. Random LHS draws satisfy that only
%   ~0.1% of the time, so scanning an entire batch for a handful of converged
%   samples would require thousands of ODE solves. Instead this harness stores
%   the first N successful samples of the batch (deterministic inputs and
%   outputs) together with their slope and a 'converged' flag. Because the
%   model is deterministic, the stored triples (Vmax, Xss, Slope, FLUXss) are
%   exact regression fixtures: tests re-run the same inputs and check the
%   outputs match, regardless of whether a given sample converged.
%
%   This harness mirrors the original sampling logic (rng(42),
%   lhsdesign_loguniform, parameter ranges, TKT enzyme handling, default
%   tspan) but runs serially in a single process and does not require SLURM.
%   The original reproduce scripts are left untouched.
%
%   Outputs (written next to this file):
%       initial_sampling_batch.mat
%       constrained_sampling_batch.mat

    here = fileparts(mfilename('fullpath'));
    repo_root = fullfile(here, '..', '..', '..');

    addpath(fullfile(repo_root, 'kineticmodel'));
    addpath(fullfile(repo_root, 'reproduce', 'initial_sampling'));
    addpath(fullfile(repo_root, 'reproduce', 'constrained_sampling'));

    % --- Configuration ---------------------------------------------------
    % 'num_samples' defaults to one batch worth (6000) so a single process can
    % finish quickly. The scripts use 6e5 (100 batches); because the tests use
    % the stored parameter vectors rather than regenerating the LHS, a smaller
    % design size keeps the same method/seed/ranges while staying tractable.
    cfg = struct( ...
        'seed', 42, ...
        'num_samples', 6000, ...      % one batch worth (script uses 6e5)
        'batch_size', 6000, ...       % matches explore_params*.m
        'batch_index', 1, ...
        'num_to_store', 8, ...        % batch samples to store per mode
        'max_scan', 60);              % cap on batch indices scanned
    cfg = parse_config(cfg, varargin{:});

    seed           = cfg.seed;
    num_samples    = cfg.num_samples;
    batch_size     = cfg.batch_size;
    batch_index    = cfg.batch_index;
    num_to_store   = cfg.num_to_store;
    max_scan       = cfg.max_scan;

    % --- Shared settings -------------------------------------------------
    rng(seed);
    [metabolite_names, reaction_names, x0, tspan, options] = Parameter_settings();
    options.Stats = 'off';
    Vmax = Vmaxvalues();
    param_names = fieldnames(Vmax);
    num_params = numel(param_names);

    start_idx = (batch_index - 1) * batch_size + 1;
    end_idx   = start_idx + batch_size - 1;

    meta = struct( ...
        'seed', seed, ...
        'num_samples', num_samples, ...
        'batch_size', batch_size, ...
        'batch_index', batch_index, ...
        'start_idx', start_idx, ...
        'end_idx', end_idx, ...
        'param_names', {param_names}, ...
        'metabolite_names', {metabolite_names}, ...
        'reaction_names', {reaction_names});

    meta.slope_thresholds = struct( ...
        'strict', 2e-7, 'medium', 1e-6, 'loose', 4e-6);

    % ---------------------------------------------------------------
    % Initial sampling (all Vmax uniform in log space over [1, 1000])
    % ---------------------------------------------------------------
    fprintf('Generating initial-sampling LHS (%d x %d)...\n', num_samples, num_params);
    rng(seed);
    [pmin_i, pmax_i] = param_ranges_initial(Vmax, param_names);
    P_initial = lhsdesign_loguniform(num_samples, pmin_i, pmax_i);

    results_initial = collect_samples(P_initial, param_names, Vmax, ...
        x0, tspan, options, start_idx, end_idx, num_to_store, max_scan);
    meta_initial = meta;
    meta_initial.mode = 'initial';
    meta_initial.P_min = pmin_i;
    meta_initial.P_max = pmax_i;

    save(fullfile(here, 'initial_sampling_batch.mat'), ...
        'results_initial', 'meta_initial', 'Vmax');
    fprintf('Saved initial_sampling_batch.mat (%d samples)\n', numel(results_initial));

    % ---------------------------------------------------------------
    % Constrained sampling (per-enzyme ranges, shared TKT expression)
    % ---------------------------------------------------------------
    fprintf('Generating constrained-sampling LHS (%d x %d)...\n', ...
        num_samples, num_params - 1);
    rng(seed);
    [pmin_c, pmax_c] = constrained_ranges(repo_root, param_names);
    P_scaled_values = lhsdesign_loguniform(num_samples, pmin_c, pmax_c);
    P_constrained = apply_tkt_transform(P_scaled_values, param_names);

    results_constrained = collect_samples(P_constrained, param_names, Vmax, ...
        x0, tspan, options, start_idx, end_idx, num_to_store, max_scan);
    meta_constrained = meta;
    meta_constrained.mode = 'constrained';
    meta_constrained.P_min = pmin_c;
    meta_constrained.P_max = pmax_c;
    meta_constrained.Kcat_TKT1 = 131.2;
    meta_constrained.Kcat_TKT2 = 69.05;

    save(fullfile(here, 'constrained_sampling_batch.mat'), ...
        'results_constrained', 'meta_constrained', 'Vmax');
    fprintf('Saved constrained_sampling_batch.mat (%d samples)\n', ...
        numel(results_constrained));
end

% ---------------------------------------------------------------------
function results = collect_samples(P, param_names, Vmax, x0, tspan, options, ...
        start_idx, end_idx, num_to_store, max_scan)
%COLLECT_SAMPLES Simulate batch samples serially and store the first N that
%   complete (reach tmax without error). Each stored sample keeps its slope and
%   a 'converged' flag so callers can tell steady states from transients.

    results = struct('sample_index', {}, 'Vmax', {}, 'Xss', {}, ...
        'Slope', {}, 'FLUXss', {}, 't_end', {}, 'max_slope', {}, ...
        'converged', {}, 'category', {});

    scan_end = min(end_idx, start_idx + max_scan - 1);
    count = 0;
    for i = start_idx:scan_end
        params = Vmax;
        for j = 1:numel(param_names)
            params.(param_names{j}) = P(i, j);
        end

        fprintf('  sample %d (%d/%d stored)...\n', i, count, num_to_store);
        try
            [T, X, FLUXss] = nodrunSimulation(params, tspan, x0, options);
        catch err
            fprintf('    skipped (solver error): %s\n', err.message);
            continue;
        end

        if isempty(T) || T(end) ~= tspan(end)
            continue;
        end

        Xss = X(end, :);
        slope = nodModel_ODE(T(end), X(end, :), params);
        max_slope = max(abs(slope));
        converged = max_slope < 4e-6;

        if ~converged
            category = '';
        elseif max_slope < 2e-7
            category = '2e-7';
        elseif max_slope < 1e-6
            category = '1e-6';
        else
            category = '4e-6';
        end

        count = count + 1;
        results(count).sample_index = i;
        results(count).Vmax = P(i, :);
        results(count).Xss = Xss;
        results(count).Slope = slope(:)';
        results(count).FLUXss = FLUXss;
        results(count).t_end = T(end);
        results(count).max_slope = max_slope;
        results(count).converged = converged;
        results(count).category = category;

        if count >= num_to_store
            break;
        end
    end

    if count < num_to_store
        warning('Only %d/%d samples stored within scan window.', ...
            count, num_to_store);
    end
end

% ---------------------------------------------------------------------
function [paramAll_min, paramAll_max] = constrained_ranges(repo_root, param_names)
%CONSTRAINED_RANGES Adapted from reproduce/constrained_sampling/param_ranges.m.
%   The bundled data/Vmax_range.mat stores the table as `Vmaxdata`; the
%   original script expects `Vmax_range`. Column layout is otherwise identical.

    S = load(fullfile(repo_root, 'data', 'Vmax_range.mat'));
    if isfield(S, 'Vmax_range')
        Vmax_range = S.Vmax_range;
    elseif isfield(S, 'Vmaxdata')
        Vmax_range = S.Vmaxdata;
    else
        error('Vmax_range.mat does not contain Vmax_range or Vmaxdata.');
    end

    num_fields = length(param_names);
    mixVmaxE_num = num_fields - 1;

    param_names_new = param_names;
    param_names_new(19, :) = [];

    param_min = ones(mixVmaxE_num, 1);
    param_max = 1000 * ones(mixVmaxE_num, 1);

    range = cell(mixVmaxE_num, 3);
    range(:, 1) = param_names_new;
    range(:, 2) = num2cell(param_min);
    range(:, 3) = num2cell(param_max);

    idx_TKT1 = find(strcmp(range(:, 1), 'TKT1'));
    for i = 1:mixVmaxE_num
        fname = range{i, 1};
        match_idx = find(strcmp(Vmax_range{:, 1}, fname), 1);
        if i == idx_TKT1
            range{i, 2} = Vmax_range{match_idx, 7};
            range{i, 3} = Vmax_range{match_idx, 9};
            continue;
        end
        if ~isempty(match_idx)
            range{i, 2} = Vmax_range{match_idx, 8};
            range{i, 3} = Vmax_range{match_idx, 10};
        end
    end

    paramAll_min = cell2mat(range(:, 2));
    paramAll_max = cell2mat(range(:, 3));
end

% ---------------------------------------------------------------------
function P_scaled = apply_tkt_transform(P_scaled_values, param_names)
%APPLY_TKT_TRANSFORM Derived TKT1/TKT2 Vmax from the shared TKT enzyme draw.
%   Mirrors the regeneration block of reproduce/constrained_sampling/explore_params.m.

    Kcat_TKT1 = 131.2;
    Kcat_TKT2 = 69.05;

    idx_TKT1 = find(strcmp(param_names, 'TKT1'));
    idx_TKT2 = find(strcmp(param_names, 'TKT2'));

    E_TKT = P_scaled_values(:, idx_TKT1);
    Vmax_TKT1 = E_TKT .* Kcat_TKT1;
    Vmax_TKT2 = E_TKT .* Kcat_TKT2;

    num_samples = size(P_scaled_values, 1);
    num_params = numel(param_names);
    P_scaled = zeros(num_samples, num_params);
    P_scaled(:, 1:idx_TKT1 - 1) = P_scaled_values(:, 1:idx_TKT1 - 1);
    P_scaled(:, idx_TKT1) = Vmax_TKT1;
    P_scaled(:, idx_TKT2) = Vmax_TKT2;
    P_scaled(:, idx_TKT2 + 1:end) = P_scaled_values(:, idx_TKT1 + 1:end);
end

% ---------------------------------------------------------------------
function cfg = parse_config(cfg, varargin)
%PARSE_CONFIG Apply name-value overrides to a configuration struct.

    if mod(numel(varargin), 2) ~= 0
        error('generate_batch_data:badArgs', 'Options must be name-value pairs.');
    end
    for k = 1:2:numel(varargin)
        name = varargin{k};
        if ~isfield(cfg, name)
            error('generate_batch_data:unknownOption', 'Unknown option: %s', name);
        end
        cfg.(name) = varargin{k + 1};
    end
end
