function Yglobal = assemble_ibr_admittance(Ygfl_rot, Ygfm_rot, cfg)
%ASSEMBLE_IBR_ADMITTANCE Assemble individual IBR admittances
% into an aggregated frequency-dependent admittance matrix

% Individual admittances must be expressed in the global dq
% reference frame prior to assembly

% Input-output ordering:
%   [d_GFL, d_GFM, q_GFL, q_GFM]

% Each IBR retains its individual dq coupling, while interactions
% between devices are introduced through network interconnection

Nibr = cfg.Nibr;
Ngfl = cfg.Ngfl;
Ngfm = cfg.Ngfm;
nfreq = cfg.nfreq;

% Initialise aggregated admittance matrix
Yglobal = complex(zeros(2*Nibr, 2*Nibr, nfreq));

% GFL admittances
for k = 1:Ngfl
    Y = squeeze(Ygfl_rot(k,:,:,:));

    idx_d = k;
    idx_q = k + Nibr;

    Yglobal(idx_d, idx_d, :) = Y(1,1,:);
    Yglobal(idx_d, idx_q, :) = Y(1,2,:);
    Yglobal(idx_q, idx_d, :) = Y(2,1,:);
    Yglobal(idx_q, idx_q, :) = Y(2,2,:);
end

% GFM admittances
for k = 1:Ngfm
    Y = squeeze(Ygfm_rot(k,:,:,:));

    base = Ngfl + k;
    idx_d = base;
    idx_q = base + Nibr;

    Yglobal(idx_d, idx_d, :) = Y(1,1,:);
    Yglobal(idx_d, idx_q, :) = Y(1,2,:);
    Yglobal(idx_q, idx_d, :) = Y(2,1,:);
    Yglobal(idx_q, idx_q, :) = Y(2,2,:);
end

end