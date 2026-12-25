function xs = scale_pqv_for_hull(model, x)
%SCALE_PQV_FOR_HULL Normalise operating coordinates to the
% coordinate system used for the convex hull representation

% The operating coordinates (p, q, v) are scaled to [-1, 1]
% using the minimum and maximum values of the training data

% Points outside the training bounds are not clipped, allowing
% the evaluation of hull membership and geometric distances

% Extract operating coordinate bounds
xmin = model.pqv_min(:);
xmax = model.pqv_max(:);
x = x(:);

% Apply min-max scaling
xs = 2*(x - xmin)./(xmax - xmin) - 1;

end