function cfg = get_ieee39_config(scenario)
%GET_IEEE39_CONFIG Define the configuration of the modified
% IEEE 39-bus test system for the selected operating scenario

% The configuration includes the IBR composition, frequency grid,
% and repository paths required for system reconstruction

% Test system and operating scenario
cfg.study_case = "IEEE 39 bus";
cfg.scenario = scenario;
cfg.scenario_tag = "scenario" + string(scenario);

% System characteristics
cfg.Nibr = 10;
cfg.Ngfl = 5;
cfg.Ngfm = 5;

% Angular frequency grid (rad/s)
cfg.w = logspace(0, log10(2*pi*3500), 1000);
cfg.nfreq = length(cfg.w);

% Locate repository root independently of the working directory
function_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(function_dir));

% Define data paths
cfg.paths.data = fullfile(repo_dir, "data", cfg.study_case);
cfg.paths.coefficients = fullfile(cfg.paths.data, "coefficients");
cfg.paths.powerflows = fullfile(cfg.paths.data, ...
    "scenarios", cfg.scenario_tag);

end