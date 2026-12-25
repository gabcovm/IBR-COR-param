function cor = assign_cor(model, PQV)
%ASSIGN_COR Assign an operating point to a unique COR based on
% its geometric membership in the operating space.

% Returns an empty array if the operating point belongs to
% multiple CORs or lies outside all convex hulls, indicating
% that weighted model evaluation is required

% Direct assignment for a single-COR model (global model)
if model.n_cors == 1
    cor = 1;
    return
end

% Normalise operating coordinates to the hull coordinate system
x = scale_pqv_for_hull(model, PQV);

% Identify all CORs containing the operating point
inside = [];

for c = 1:model.n_cors
    eqs = model.hull_equations{c};
    if point_in_hull(x, eqs)
        inside(end+1) = c;
    end
end

% Return the COR index only if the assignment is unique
if length(inside) == 1
    cor = inside;
else
    cor = [];
end

end