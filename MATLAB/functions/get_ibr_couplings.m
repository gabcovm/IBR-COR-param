function coupling = get_ibr_couplings(scenario)
%GET_IBR_COUPLINGS Identify the coupling interfaces between
% individual IBRs and the rest of the system (RoS)
%
% The function identifies coupling lines, maps connection buses
% from the original network to the reduced RoS network, and
% extracts the corresponding steady-state voltage angles
%
% Each IBR is assumed to be connected to the RoS through
% a single coupling line

% Extract network incidence matrix and IBR bus indices

Tbl = scenario.Tbl;

GFM = scenario.GFM_bus(:);
GFL = scenario.GFL_bus(:);

Nb = size(Tbl,1);

% Identify buses removed from the original network
ibr_buses = unique([GFM; GFL]);

% Identify buses retained in the reduced RoS network
red_buses = setdiff((1:Nb)',ibr_buses,'stable');

% Map original bus indices to reduced network indices
bus_map = zeros(Nb,1);
bus_map(red_buses) = 1:numel(red_buses);

% Initialise
coupling.GFM_line = zeros(numel(GFM),1);
coupling.GFL_line = zeros(numel(GFL),1);

coupling.GFM_bus = zeros(numel(GFM),1);
coupling.GFL_bus = zeros(numel(GFL),1);

coupling.GFM_bus2 = zeros(numel(GFM),1);
coupling.GFL_bus2 = zeros(numel(GFL),1);

% Identify GFM couplings
for k = 1:numel(GFM)

    line_idx = find(Tbl(GFM(k),:) ~= 0);

    assert(numel(line_idx)==1, ...
        'GFM bus %d must have exactly one coupling line',GFM(k));

    bus_idx = find(Tbl(:,line_idx) ~= 0);
    bus_idx(bus_idx == GFM(k)) = [];

    assert(numel(bus_idx)==1, ...
        'Invalid GFM coupling for bus %d',GFM(k));

    coupling.GFM_line(k) = line_idx;
    coupling.GFM_bus(k) = bus_idx;
    coupling.GFM_bus2(k) = bus_map(bus_idx);

end

% Identify GFL couplings
for k = 1:numel(GFL)

    line_idx = find(Tbl(GFL(k),:) ~= 0);

    assert(numel(line_idx)==1, ...
        'GFL bus %d must have exactly one coupling line',GFL(k));

    bus_idx = find(Tbl(:,line_idx) ~= 0);
    bus_idx(bus_idx == GFL(k)) = [];

    assert(numel(bus_idx)==1, ...
        'Invalid GFL coupling for bus %d',GFL(k));

    coupling.GFL_line(k) = line_idx;
    coupling.GFL_bus(k) = bus_idx;
    coupling.GFL_bus2(k) = bus_map(bus_idx);

end

% Verify that all connection buses belong to the reduced network
assert(all(coupling.GFM_bus2 > 0), ...
    'Some GFM coupling buses are not in the reduced network');

assert(all(coupling.GFL_bus2 > 0), ...
    'Some GFL coupling buses are not in the reduced network');

% Extract steady-state voltage angles at the coupling buses
% for subsequent reference frame transformations
coupling.theta_gfm = deg2rad(scenario.th(coupling.GFM_bus));
coupling.theta_gfl = deg2rad(scenario.th(coupling.GFL_bus));

coupling.GFM_line = coupling.GFM_line(:).';
coupling.GFL_line = coupling.GFL_line(:).';

coupling.GFM_bus = coupling.GFM_bus(:).';
coupling.GFL_bus = coupling.GFL_bus(:).';

coupling.GFM_bus2 = coupling.GFM_bus2(:).';
coupling.GFL_bus2 = coupling.GFL_bus2(:).';

end