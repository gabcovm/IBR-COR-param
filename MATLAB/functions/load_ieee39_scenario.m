function scenario = load_ieee39_scenario(cfg)
%LOAD_IEEE39_SCENARIO Load the operating scenario of the modified
% IEEE 39-bus test system

% The loaded data include steady-state operating quantities,
% network topology, IBR coupling buses, and electrical
% quantities

% Path
file = fullfile(cfg.paths.powerflows, ...
    "vars_scenario" + string(cfg.scenario) + ".mat");

% Load the power flow variables required for system reconstruction
scenario = load(file, ...
    "V", "GFM_bus", "GFL_bus", "th", "Tbl", ...
    "Vcmplx", "I_B", "I_L", "P", "Q", "R", ...
    "Sgfl", "Sgfm", "Vgfmcoup", "Vgflcoup");

end