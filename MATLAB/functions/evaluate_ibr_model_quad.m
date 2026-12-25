
function Y = evaluate_ibr_model_quad(model, PQV, use_global)
%EVALUATE_IBR_MODEL_QUAD Evaluate a second-order parametric IBR
% admittance model at a specified operating point PQV=(p, q, v)

% Operating coordinates are standardised using the scaling
% parameters obtained during model training

% Local models are evaluated by default. If a unique COR assignment
% is not possible, the admittance is estimated as a weighted
% combination of the eligible local models

% The global model can be selected explicitly through use_global

if nargin < 3
    use_global = false;
end

% Initialise the estimated frequency response
nfreq = numel(model.global_model.w);
Y = complex(zeros(4, nfreq));

% Evaluate the global parametric model
if use_global || model.n_cors == 1

    for fr = 1:4
        % Standardise operating coordinates and construct polynomial basis
        mu = reshape(model.global_model.scaler_mean(fr,:), 3, 1);
        sigma = reshape(model.global_model.scaler_scale(fr,:), 3, 1);
    
        x = (PQV(:) - mu) ./ sigma;
        phi = quadratic_features(x);
        
        % Evaluate the frequency-dependent polynomial model
        beta = reshape(model.global_model.coefs(fr,:,:), nfreq, 9);
        b = reshape(model.global_model.intercepts(fr,:), nfreq, 1);

        Y(fr,:) = (beta*phi + b).';
    end

else
    % COR assignation
    cor = assign_cor(model, PQV);

    if isempty(cor)
        % Determine COR weights when no unique assignment exists
        weights = hull_weights(model, PQV, 1);
        
        % Evaluate and combine the local parametric models
        for c = find(weights > 0).'
            for fr = 1:4
                mu = reshape(model.local_model.scaler_mean(c,fr,:), 3, 1);
                sigma = reshape(model.local_model.scaler_scale(c,fr,:), 3, 1);

                x = (PQV(:) - mu) ./ sigma;
                phi = quadratic_features(x);

                beta = reshape(model.local_model.coefs(c,fr,:,:), nfreq, 9);
                b = reshape(model.local_model.intercepts(c,fr,:), nfreq, 1);

                Y(fr,:) = Y(fr,:) + weights(c)*(beta*phi + b).';
            end
        end

    else
        % Evaluate the local model associated with the assigned COR
        for fr = 1:4
            mu = reshape(model.local_model.scaler_mean(cor,fr,:), 3, 1);
            sigma = reshape(model.local_model.scaler_scale(cor,fr,:), 3, 1);

            x = (PQV(:) - mu) ./ sigma;
            phi = quadratic_features(x);

            beta = reshape(model.local_model.coefs(cor,fr,:,:), nfreq, 9);
            b = reshape(model.local_model.intercepts(cor,fr,:), nfreq, 1);

            Y(fr,:) = (beta*phi + b).';
        end
    end
end

end


function phi = quadratic_features(x)

P = x(1);
Q = x(2);
V = x(3);

% Exact sklearn PolynomialFeatures(degree=2, include_bias=False) order
phi = [
    P;
    Q;
    V;
    P^2;
    P*Q;
    P*V;
    Q^2;
    Q*V;
    V^2
    ];

end
