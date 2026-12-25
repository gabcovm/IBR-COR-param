function Y = evaluate_ibr_model(model, PQV, use_global)
%EVALUATE_IBR_MODEL Evaluate a first-order parametric IBR admittance
% model at a specified operating point PQV = (p, q, v)

% Local models are evaluated by default. If a unique COR assignment
% is not possible, the admittance is estimated as a weighted
% combination of the eligible local models

% The global model can be selected explicitly through use_global

if nargin < 3
    use_global = false;
end

% Initialise the estimated frequency response
nfreq = length(model.global_model.w);
Y = complex(zeros(4,nfreq));

% Evaluate global parametric model
if use_global || model.n_cors == 1
    coefs = model.global_model.coefs;
    intercepts = model.global_model.intercepts;

    for fr = 1:4
        beta = squeeze(coefs(fr,:,:));       % nfreq x 3
        b = squeeze(intercepts(fr,:)).';     % nfreq x 1
        Y(fr,:) = (beta*PQV(:) + b).';
    end

else
    % COR assignation
    cor = assign_cor(model, PQV);

    if isempty(cor)
        % Determine COR weights when no unique assignment exists
        weights = hull_weights(model, PQV, 1);
        
        % Evaluate and combine the local parametric models
        for c = 1:model.n_cors
            for fr = 1:4
                beta = squeeze(model.local_model.coefs(c,fr,:,:));
                b = squeeze(model.local_model.intercepts(c,fr,:));
                Y(fr,:) = Y(fr,:) + weights(c)*(beta*PQV(:) + b).';
            end
        end

    else
        % Evaluate the local model associated with the assigned COR
        for fr = 1:4
            beta = squeeze(model.local_model.coefs(cor,fr,:,:));
            b = squeeze(model.local_model.intercepts(cor,fr,:));
            Y(fr,:) = (beta*PQV(:) + b).';
        end
    end
end

end