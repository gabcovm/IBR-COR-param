function metrics = compute_modal_metrics(sys, cfg)
%COMPUTE_MODAL_METRICS Compute eigenvalues and modal metrics
% from a state-space representation of the interconnected system

% Modal observability, controllability, and state participation
% factors are computed using biorthogonally normalised eigenvectors

% Oscillatory modes of interest are selected according to the
% specified frequency and damping ratio thresholds

% State-space matrices
A = sys.A;
B = sys.B;
C = sys.C;
D = sys.D;

% Eigendecomposition
[V,Lambda,W] = eig(A);
ev = diag(Lambda)/(2*pi);

% Biorthogonal normalisation of left and right eigenvectors
% such that W(:,k)' * V(:,k) = 1 for each mode
for k = 1:size(A,1)
    alpha = W(:,k)' * V(:,k);

    V(:,k) = V(:,k) / sqrt(alpha);
    W(:,k) = W(:,k) / conj(sqrt(alpha));
end

% Compute damping ratios and select oscillatory modes of interest
dr = -real(ev)./abs(ev);
idx_oi = find(dr < cfg.min_damping & ...
              imag(ev) < cfg.freq_range & ...
              imag(ev) > 0);

% Initialise modal metric matrices
obs = zeros(length(idx_oi), size(C,1));
ctrl = zeros(length(idx_oi), size(B,2));
pf = zeros(length(idx_oi), size(A,1));

% Compute modal metrics for the selected modes
for k = 1:length(idx_oi)
    idx = idx_oi(k);

    obs(k,:) = abs(C * V(:,idx));
    ctrl(k,:) = abs(W(:,idx)' * B);
    pf(k,:) = abs(V(:,idx) .* W(:,idx));
end

% Store state-space matrices and modal analysis results
metrics.A = A;
metrics.B = B;
metrics.C = C;
metrics.D = D;
metrics.ev = ev;
metrics.ev_idx = idx_oi;
metrics.ev_oi = ev(idx_oi);
metrics.dr = dr;
metrics.obs = obs;
metrics.ctrl = ctrl;
metrics.pf = pf;
metrics.V = V;
metrics.W = W;

end
