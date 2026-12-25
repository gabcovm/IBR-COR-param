function weights = hull_weights(model, PQV, tau, max_nearest_cors)
%HULL_WEIGHTS Compute geometric weights for local model evaluation
% when a unique COR assignment is not possible

% If the operating point belongs to multiple convex hulls, only
% the corresponding CORs are considered

% If the operating point lies outside all convex hulls, the nearest
% CORs are selected based on the maximum normalised hull violation

% Exponential weights are assigned to the eligible CORs and
% normalised to form a convex combination of their local models

% Default weighting parameter
if nargin < 3
    tau = 1;
end

% Default number of nearest CORs for points outside all hulls
if nargin < 4
    max_nearest_cors = 2;
end

assert(tau > 0, 'tau must be positive');

K = model.n_cors;

% Normalise operating coordinates to the hull coordinate system
x = scale_pqv_for_hull(model, PQV);
x = x(:);

% Initialise hull distances and membership indicators
d = zeros(K,1);
inside = false(K,1);

for c = 1:K
    % Extract convex hull inequalities in the form A*x + b <= 0
    eqs = model.hull_equations{c};

    A = eqs(:,1:end-1);
    b = eqs(:,end);

    vals = A*x + b;

    % Hull membership
    inside(c) = all(vals <= 1e-10);

    % Maximum positive normalized facet violation
    % The distance measure is zero inside the convex hull
    normal_norms = vecnorm(A,2,2);

    signed_dist = vals ./ normal_norms;

    d(c) = max(max(signed_dist,0));

end

% Select elegible CORs


if any(inside)
    % Select only CORs containing the operating point
    eligible = find(inside);

else
    % Select the nearest CORs according to the hull distance measure
    [~,order] = sort(d,'ascend');

    eligible = order(1:min(max_nearest_cors,K));

end

% Weighting

% Non-eligible CORs retain zero weight
weights = zeros(K,1);
d_eligible = d(eligible);

w = exp(-(d_eligible - min(d_eligible))/tau);

% Normalize weights to obtain a convex combination
weights(eligible) = w/sum(w);

end
