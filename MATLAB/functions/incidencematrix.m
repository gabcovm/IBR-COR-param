function T = incidencematrix(branch_data)
%INCIDENCEMATRIX Construct the bus-to-branch incidence matrix
% of the system topology

% The first two columns of branch_data contain the sending-end
% and receiving-end bus indices, respectively

% Each column of T represents a branch, with +1 at the sending
% bus and -1 at the receiving bus

% Extract branch connectivity
from_bus = branch_data(:,1);
to_bus = branch_data(:,2);

% Determine network dimensions
num_buses = max([from_bus; to_bus]);
num_lines = length(from_bus);

% Initialise the incidence matrix
T = zeros(num_buses, num_lines);

% Populate the incidence matrix according to branch orientation
for i = 1:num_lines
  T(from_bus(i), i) = 1;
  T(to_bus(i), i) = -1;
end

end
