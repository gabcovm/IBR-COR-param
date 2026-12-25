function inside = point_in_hull(x, equations, tol)
%POINT_IN_HULL Check whether a point belongs to a convex hull
% defined by linear inequalities of the form A*x + b <= 0.

% The point x must be expressed in the same normalised coordinate
% system as the convex hull

% Points on the hull boundary are considered inside, within
% the specified numerical tolerance

if nargin < 3
    tol = 1e-10;
end

% Extract facet normals and offsets
A = equations(:, 1:end-1);
b = equations(:, end);

% Check whether all hull inequalities are satisfied
inside = all(A*x(:) + b <= tol);

end