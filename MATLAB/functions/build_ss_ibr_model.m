function [Gibr, tfc_estim, fit_info] = ...
        build_ss_ibr_model(Yibr, w, cfg)
%BUILD_SS_IBR_MODEL Identify and assemble IBR state-space models
% from their estimated frequency responses.
%
% Device-specific state labels are retained in the aggregated model
% to enable state-to-device mapping for subsequent modal analysis

ssoptions = ssestOptions;
ssoptions.EnforceStability = false;
ssoptions.SearchOptions.MaxIterations = 2;

% Identification and evaluation frequency ranges
f = w(:)/(2*pi);

mask_fit = f <= cfg.fit_max_hz;
mask_eval = f <= cfg.fit_eval_hz;

Gibr = ss(zeros(2*cfg.Nibr, 2*cfg.Nibr));

tfc_estim = cell(1,cfg.Nibr);
fit_info = cell(1,cfg.Nibr);

parfor k = 1:cfg.Nibr

    if k <= cfg.Ngfl
        orders = cfg.gfl_order;
        tag = "GFL-(" + string(k) + ")-";
    else
        orders = cfg.gfm_order;
        tag = "GFM-(" + string(k-cfg.Ngfl) + ")-";
    end

    % Individual IBR admittance
    idx = [k k+cfg.Nibr];

    Yk = Yibr(idx,idx,:);

    data_id = idfrd(frd(Yk(:,:,mask_fit),w(mask_fit)));

    % Reference response for evaluating the rational approximation
    Yref = reshape(Yk(:,:,mask_eval),4,[]);

    scores = inf(numel(orders),1);
    stable = false(numel(orders),1);

    candidates = cell(numel(orders),1);

    for jj = 1:numel(orders)

        candidate = ssest(data_id,orders(jj),ssoptions);

        Yhat = freqresp(ss(candidate),w(mask_eval));
        Yhat = reshape(Yhat,4,[]);

        % Mean relative Frobenius error
        err = vecnorm(Yref-Yhat,2,1) ./ ...
            max(vecnorm(Yref,2,1),eps);

        scores(jj) = 100*mean(err);

        stable(jj) = isstable(ss(candidate));

        candidates{jj} = candidate;

    end

    % Only retain standalone stable device representations
    eligible_scores = scores;
    eligible_scores(~stable) = inf;

    %[best_error,best_idx] = min(eligible_scores);
    min_error = min(eligible_scores);

    if ~isfinite(min_error)
        error('No admissible realization found for %s',tag);
    end

    % Select the lowest order with comparable fitting accuracy
    tol = 0.05;

    eligible_idx = find( ...
        eligible_scores <= (1+tol)*min_error);

    [~,j] = min(orders(eligible_idx));

    best_idx = eligible_idx(j);
    best_error = scores(best_idx);

    if ~isfinite(best_error)
        error('No admissible realization found for %s',tag);
    end

    model_id = candidates{best_idx};

    % Preserve device-level state identification
    state_names = tag + string(1:size(model_id.A,1));
    model_id.StateName = cellstr(state_names);

    tfc_estim{k} = model_id;

    fit_info{k} = struct( ...
        'orders',orders(:), ...
        'errors',scores, ...
        'stable',stable, ...
        'selected_order',orders(best_idx), ...
        'selected_error',best_error);

end

% Assemble individual IBR realizations
for k = 1:cfg.Nibr

    idx = [k k+cfg.Nibr];

    Gibr(idx,idx) = tfc_estim{k};

end

end