%% System reconstruction using parametric IBR models
% Modified IEEE 39-bus test system
clear; clc; close all;
addpath('functions')

cfg = get_ieee39_config('2');
scenario = load_ieee39_scenario(cfg);
coupling = get_ibr_couplings(scenario);

Ygfm_rot = complex(zeros(cfg.Ngfm, 2, 2, cfg.nfreq));
Ygfl_rot = complex(zeros(cfg.Ngfl, 2, 2, cfg.nfreq));

coupling_conv = diag(scenario.Tbl(coupling.GFM_bus,coupling.GFM_line));

for k = 1:cfg.Ngfm
    model = load(fullfile(cfg.paths.coefficients, "coefs_gfm_" + k + "_quad.mat"));
    model = model.model;

    S = scenario.Sgfm(k);
    V = scenario.Vgfmcoup(k);
    PQV = [real(S); imag(S); V];

    Yvec = coupling_conv(k)*evaluate_ibr_model_quad(model, PQV);
    Y(1,1,:) = Yvec(1,:);
    Y(1,2,:) = Yvec(2,:);
    Y(2,1,:) = Yvec(3,:);
    Y(2,2,:) = Yvec(4,:);

    Ygfm_rot(k,:,:,:) = rotate_admittance(Y, coupling.theta_gfm(k));

end

coupling_conv = diag(scenario.Tbl(coupling.GFL_bus,coupling.GFL_line));

for k = 1:cfg.Ngfl
    model = load(fullfile(cfg.paths.coefficients, "coefs_gfl_" + k + "_quad.mat"));
    model = model.model;

    S = scenario.Sgfl(k);
    V = scenario.Vgflcoup(k);
    PQV = [real(S); imag(S); V];

    Yvec = coupling_conv(k)*evaluate_ibr_model_quad(model, PQV);
    Y(1,1,:) = Yvec(1,:);
    Y(1,2,:) = Yvec(2,:);
    Y(2,1,:) = Yvec(3,:);
    Y(2,2,:) = Yvec(4,:);

    Ygfl_rot(k,:,:,:) = rotate_admittance(Y, coupling.theta_gfl(k));

end

Yibr_est = assemble_ibr_admittance(Ygfl_rot, Ygfm_rot, cfg);
ref = load(fullfile(cfg.paths.powerflows, ...
                    "dynmodel_scenario" + string(cfg.scenario) + ".mat"));

Zgrid = freqresp(ref.gridmodel, cfg.w);
Yibr_true = freqresp(ref.ibrmodel, cfg.w);

closed_true = close_loop_admittance(Yibr_true, Zgrid);
closed_est = close_loop_admittance(Yibr_est, Zgrid);

%% State-space representation
% configuration

cfg.gfl_order = 11:12;
cfg.gfm_order = 6:8;
cfg.fit_max_hz = 700;
cfg.fit_eval_hz = 700;
[Gibr, tfc_estim] = build_ss_ibr_model(Yibr_est, cfg.w, cfg);

closed_estim = feedback(ref.gridmodel, Gibr, 1);
closed_model = feedback(ref.gridmodel, ref.ibrmodel, 1);

cfg.min_damping = 0.15;
cfg.freq_range = 40;
metrics_est = compute_modal_metrics(closed_estim, cfg);
metrics_mb = compute_modal_metrics(closed_model, cfg);

figure('Units', 'inches', 'Position', [1 1 2.5 2.2], 'Renderer', 'painters');

hold on
set(gca,'TickLabelInterpreter','latex', 'LabelFontSizeMultiplier', 1.1)
grid on
box on
zeta = 0.15;
theta = acos(zeta);
y = linspace(-1e3,1e3,301);
x = -abs(y)*cot(theta);   % LHP only
X = [0, x, 0];
Y = [y(1), y, y(end)];

colours = {
    [0.00 0.55 0.55]   
    [0.90 0.70 0.00]   
    [0.75 0.15 0.20]   
    [0.55 0.55 0.55]   
    };


patch(X, Y, [0.7 0.7 0.7], 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'handlevisibility','off');

text(-2.45, 18,'$\zeta=15\%$', 'interpreter','latex', 'fontsize',10,'color',[0.2 0.2 0.2])

scatter(real(metrics_mb.ev), imag(metrics_mb.ev), 60, ...
    'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', 'k', ...
    'MarkerFaceAlpha', 1, 'MarkerEdgeAlpha', 1, 'Linewidth',1);

scatter(real(metrics_est.ev), imag(metrics_est.ev), 60, ...
    'x', 'MarkerFaceColor', [0.9 0 0], 'MarkerEdgeColor', colours{1}(1:3), ...
    'MarkerFaceAlpha', 1, 'LineWidth',1); 

xlim([-8,1])
ylim([-25,25])
xlabel('Re $\lambda$ (Hz)', 'interpreter','latex')
ylabel('Im $\lambda$ (Hz)', 'interpreter','latex')

legend({'Model-based', 'Estimated'},'interpreter','latex','location','northwest')
xlim([-8, 0.75])
ylim([-20,20])

%% Frequency-response visualisation

fig = figure('Units','inches', ...
            'Position',[1 1 5 3.4], ...
            'Color','w', ...
            'Renderer','painters');

tl = tiledlayout(fig,2,2, ...
            'TileSpacing','compact', ...
            'Padding','compact');

ibr_idx_list = [1 7]; % GFM at bus 6, and GFL at bus 22

fontsize = 9;

cols_true = {
    [0.35 0.70 0.71]
    [0.95 0.76 0.30]
};

cols_est = {
    [0.00 0.35 0.36]
    [0.65 0.42 0.00]
};

lw_true = 1.6;
lw_est  = 0.85;

f = cfg.w(:)/(2*pi);

axs = gobjects(2,2);
h = gobjects(2,2);

for k = 1:2

    for i = 1:2

        ax = nexttile(tl,2*(k-1)+i);
        axs(k,i) = ax;

        hold(ax,'on');
        box(ax,'on');

        for n = 1:numel(ibr_idx_list)

            %frames = [0 0; 0 1];  % dd, dq
            frames = [0 0; 1 1];  % dd, qq
            %frames = [0 1; 1 0];  % dq, qd
            %frames = [0 0; 0 1];  % dd, dq

            ibr_idx = ibr_idx_list(n);

            row = ibr_idx + frames(i,1)*cfg.Nibr;
            col = ibr_idx + frames(i,2)*cfg.Nibr;
            
            Ytrue = squeeze(closed_true.Y(row,col,:));
            Yest  = squeeze(closed_est.Y(row,col,:));

            % Mag. and phase
            if k == 1
                ytrue = 20*log10(abs(Ytrue));
                yest  = 20*log10(abs(Yest));

            else
                ytrue = rad2deg(angle(Ytrue));
                yest  = rad2deg(angle(Yest));

            end

            % Model-based plot
            htrue = plot(ax,f,ytrue, ...
                'Color',cols_true{n}, ...
                'LineStyle','-', ...
                'LineWidth',lw_true);

            % Estimated plot
            hest = plot(ax,f,yest, ...
                'Color',cols_est{n}, ...
                'LineStyle','--', ...
                'LineWidth',lw_est);
            if k == 1 && i == 1
                h(n,1) = htrue;
                h(n,2) = hest;

            end

        end

        set(ax, ...
            'XScale','log', ...
            'TickLabelInterpreter','latex', ...
            'FontSize',fontsize, ...
            'LineWidth',0.65, ...
            'TickDir','in', ...
            'TickLength',[0.025 0.025], ...
            'XGrid','off', ...
            'YGrid','on', ...
            'XMinorGrid','off', ...
            'YMinorGrid','off', ...
            'XMinorTick','on', ...
            'YMinorTick','off', ...
            'GridAlpha',0.12, ...
            'GridLineStyle',':', ...
            'Layer','top');

        xlim(ax,[min(f) 500]);
        xticks(ax,[1 10 100]);

        % x- and y-limits
        if k == 1
            ylim(ax,[-40 45]);
            yticks(ax,[-40 -20 0 20 40]);
            
            if strcmp(cfg.scenario, '1')
                xline(13.12, 'LineWidth', 1, 'Color',[0.8 0.8 0.8 0.8]);
                text(ax,13.12*2,-20, ...
                    {'13.12 Hz','mode'}, ...
                    'FontSize',8, ...
                    'Color',cols_est{2}, ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle');

            elseif strcmp(cfg.scenario, '2')
                xline(13.09, 'LineWidth', 1, 'Color',[0.8 0.8 0.8 0.8]);
                xline(5.7, 'LineWidth', 1, 'Color',[0.8 0.8 0.8 0.8]);
                % Low-frequency mode - left
                text(ax,5.77/2,-20, ...
                    {'5.77 Hz','mode'}, ...
                    'FontSize',8, ...
                    'Color',cols_est{1}, ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle');

                % Higher-frequency mode - right
                text(ax,13.09*2,-20, ...
                    {'13.09 Hz','mode'}, ...
                    'FontSize',8, ...
                    'Color',cols_est{2}, ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle');
            end
        else

            ylim(ax,[-200 200]);
            yticks(ax,[-180 -90 0 90 180]);

        end
        if k == 2
            xlabel(ax,'Frequency (Hz)', ...
                'Interpreter','latex');
        end
    end
end

ylabel(axs(1,1),'Mag. (dB)', ...
    'Interpreter','latex');

ylabel(axs(2,1),'Phase (deg.)', ...
    'Interpreter','latex');

%% System-level modal validation

mb  = metrics_mb;
est = metrics_est;

N_modes = 10;
f_min = 0.1;
f_max = 40;

% Eigenvalues (already divided by 2*pi)
lambda_mb  = mb.ev(:);
lambda_est = est.ev(:);

f_mb  = imag(lambda_mb);
f_est = imag(lambda_est);

zeta_mb  = -real(lambda_mb)./abs(lambda_mb);
zeta_est = -real(lambda_est)./abs(lambda_est);

% Select oscillatory modes with positive imaginary part
idx_mb  = find(f_mb  >= f_min & f_mb  <= f_max);
idx_est = find(f_est >= f_min & f_est <= f_max);

% Select least-damped model-based modes
[~, order] = sort(zeta_mb(idx_mb));

N_modes = min(N_modes, numel(idx_mb));
idx_mb = idx_mb(order(1:N_modes));

assert(~isempty(idx_mb) && ~isempty(idx_est), ...
    'No candidate oscillatory modes found.');

% One-to-one eigenvalue matching
Lmb  = lambda_mb(idx_mb);
Lest = lambda_est(idx_est);

cost = abs(Lmb - Lest.') ./ max(abs(Lmb), eps);

pairs = sortrows(matchpairs(cost,1),1);

im = idx_mb(pairs(:,1));
ie = idx_est(pairs(:,2));

N = size(pairs,1);

assert(N > 0, 'No modes matched.');

if N < N_modes
    warning('Only %d of %d modes were matched.', N, N_modes);
end

% Modal assurance criterion (MAC)

% Output modal directions
Om = mb.C  * mb.V(:,im);
Oe = est.C * est.V(:,ie);

% Input modal directions (stored as columns)
Cm = (mb.W(:,im)'  * mb.B).';
Ce = (est.W(:,ie)' * est.B).';

% Column-wise MAC
MAC = @(X,Y) abs(sum(conj(X).*Y,1)).^2 ./ ...
    (sum(abs(X).^2,1).*sum(abs(Y).^2,1));

Output_MAC = MAC(Om,Oe).';
Input_MAC  = MAC(Cm,Ce).';

% Modal validation metrics

Mode = (1:N)';

Freq_MB  = f_mb(im);
Freq_Est = f_est(ie);

Damping_MB_pct  = 100*zeta_mb(im);
Damping_Est_pct = 100*zeta_est(ie);

Freq_Error_Hz  = abs(Freq_MB - Freq_Est);
Freq_Error_pct = 100*Freq_Error_Hz./Freq_MB;
Damping_Error_pp = abs(Damping_MB_pct - Damping_Est_pct);

T_modal = table(Mode, ...
    Freq_MB, Freq_Est, Freq_Error_Hz, Freq_Error_pct, ...
    Damping_MB_pct, Damping_Est_pct, Damping_Error_pp, ...
    Output_MAC, Input_MAC);

disp(T_modal);


% Modal validation figures

colors = [0.95 0.76 0.30;
    0.71 0.18 0.27];

font_size = 11;
freq_labels = compose('%.2f',Freq_MB);

% Data, title, ylabel, legend, ylimits and yticks
plots = {
    [Damping_MB_pct, Damping_Est_pct], ...
    'Modal damping', 'Damping ratio (\%)', ...
    {'Model-based','Estimated'}, [0 65], 0:20:60;

    [Output_MAC, Input_MAC], ...
    'Modal agreement', 'MAC', ...
    {'Output MAC','Input MAC'}, [0 1.05], 0:0.25:1
    };

for k = 1:size(plots,1)

    fig = figure('Units','inches', ...
        'Position',[1 1 5 3.4], ...
        'Color','w', ...
        'Renderer','painters');

    ax = axes(fig);

    b = bar(ax,1:N,plots{k,1}, ...
        'grouped','BarWidth',0.9,'EdgeColor','none');

    for j = 1:2
        b(j).FaceColor = colors(j,:);
    end

    title(ax,plots{k,2}, ...
        'Interpreter','latex','FontWeight','normal');

    ylabel(ax,plots{k,3},'Interpreter','latex');
    xlabel(ax,'Modal frequency (Hz)','Interpreter','latex');

    xticks(ax,1:N);
    xticklabels(ax,freq_labels);
    xtickangle(ax,45);

    xlim(ax,[0.4 N+0.6]);
    ylim(ax,plots{k,5});
    yticks(ax,plots{k,6});

    lg = legend(ax,plots{k,4}, ...
        'Location','southoutside', ...
        'Orientation','horizontal', ...
        'Interpreter','latex', ...
        'Box','off');

    lg.ItemTokenSize = [14 8];

    set(ax, ...
        'FontName','Times New Roman', ...
        'FontSize',font_size, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',0.5, ...
        'TickDir','in', ...
        'TickLength',[0.015 0.015], ...
        'Box','on', ...
        'YGrid','on', ...
        'XGrid','off', ...
        'GridLineStyle',':', ...
        'GridAlpha',0.15, ...
        'Layer','top', ...
        'Units','normalized', ...
        'Position',[0.14 0.32 0.82 0.57]);

end