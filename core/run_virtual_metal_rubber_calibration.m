% Virtual cyclic tests generated from the three-branch material model.
% All noisy observations are synthetic. Parameter recovery checks the
% identification pipeline; it is not independent physical validation.
script_dir = fileparts(mfilename('fullpath'));
addpath(script_dir);
par = preload3dof_default_parameters();
out_dir = fullfile(script_dir, 'results');
if ~exist(out_dir,'dir'), mkdir(out_dir); end
rng(20261020,'twister');

% Multiple amplitudes separate linear/nonlinear elastic terms; multiple
% frequencies help distinguish velocity loss from rate-independent memory.
amplitude_mm = [0.25, 0.50, 1.00, 1.50, 2.00, 1.50, 1.50];
frequency_hz = [1.00, 1.00, 1.00, 1.00, 1.00, 0.50, 2.00];
sample_rate = 400;
cycle_count = 3;
replicate_count = 200;
display_cycle_count = 5;
data = cell(numel(amplitude_mm),1);
for j = 1:numel(amplitude_mm)
    f = frequency_hz(j);
    t = (0:1/sample_rate:cycle_count/f)';
    x = amplitude_mm(j)*1e-3*sin(2*pi*f*t);
    v = amplitude_mm(j)*1e-3*2*pi*f*cos(2*pi*f*t);
    retain = t >= (cycle_count-1)/f;
    data{j} = struct('t',t,'x',x,'v',v,'retain',retain, ...
        'amplitude_mm',amplitude_mm(j),'frequency_hz',f);
end

scale = [3.3e4, 2e6, 1.8e9, 100, 3.2e3, 1.5e4, 5e3];
lower = [2.5e4, 0.8e6, 0.6e9, 30, 1.0e3, 0.7e4, 0.2e4]./scale;
upper = [4.2e4, 3.2e6, 3.0e9, 250, 6.0e3, 2.5e4, 0.9e4]./scale;
start = [3.3e4, 2e6, 1.8e9, 100, 3.2e3, 1.5e4, 5e3]./scale;
opts = optimoptions('lsqnonlin','Display','off','Algorithm','trust-region-reflective', ...
    'MaxIterations',100,'MaxFunctionEvaluations',1400, ...
    'FunctionTolerance',1e-11,'StepTolerance',1e-11);

true_parameters = zeros(3,7);
estimated_parameters = zeros(3,7);
residual_rms = zeros(3,1);
recovery_error_percent = zeros(3,7);
plot_data = cell(3,1);
for i = 1:3
    true_parameters(i,:) = [par.material.k1_reference(i), ...
        par.material.k2(i), par.material.k3(i), ...
        par.material.c1(i)+par.material.c2(i), ...
        par.material.hysteresis_A(i), ...
        par.material.hysteresis_beta(i), ...
        par.material.hysteresis_gamma(i)];
    observations = cell(numel(data),1);
    for j = 1:numel(data)
        F = force_at_condition(true_parameters(i,:),data{j});
        F = F(data{j}.retain);
        raw_noise = zeros(numel(F),replicate_count);
        for r = 1:replicate_count
            sigma = 0.16 + 0.006*abs(F); % N; synthetic sensor noise.
            raw_noise(:,r) = sigma.*randn(size(F));
        end
        observations{j} = F + mean(raw_noise,2);
        if j == 2
            plot_data{i}.x_mm = data{j}.x(data{j}.retain)*1e3;
            plot_data{i}.single_noisy = F + mean(raw_noise(:,1:display_cycle_count),2);
        end
    end
    residual_fun = @(z) stacked_residual(z.*scale,data,observations);
    [zfit,~,resid,exitflag] = lsqnonlin(residual_fun,start,lower,upper,opts);
    if exitflag <= 0
        warning('Branch %d optimizer exit flag %d',i,exitflag);
    end
    estimated_parameters(i,:) = zfit.*scale;
    residual_rms(i) = sqrt(mean(resid.^2));
    recovery_error_percent(i,:) = 100*(estimated_parameters(i,:) ...
        - true_parameters(i,:))./true_parameters(i,:);
    plot_data{i}.fit = force_at_condition(estimated_parameters(i,:),data{2});
    plot_data{i}.fit = plot_data{i}.fit(data{2}.retain);
    fprintf('branch %d, exit %d, residual RMS %.5f N\n', ...
        i,exitflag,residual_rms(i));
    disp(table(true_parameters(i,:)',estimated_parameters(i,:)', ...
        recovery_error_percent(i,:)', ...
        'VariableNames',{'truth','recovered','relative_error_percent'}, ...
        'RowNames',{'k1','k2','k3','c_sum','A_BW','beta','gamma'}));
end

% c1 and c2 are structurally inseparable when rate exponent is one.
% Recover c1 only under the documented c2 convention from the model file.
c2_convention = par.material.c2;
c1_conditional = estimated_parameters(:,4) - c2_convention;
summary = table((1:3)', ...
    estimated_parameters(:,1),estimated_parameters(:,2), ...
    estimated_parameters(:,3),estimated_parameters(:,4),c1_conditional, ...
    c2_convention,estimated_parameters(:,5),estimated_parameters(:,6), ...
    estimated_parameters(:,7),residual_rms, ...
    'VariableNames',{'branch','k1_N_per_m','k2_N_per_m2','k3_N_per_m3', ...
    'c_sum_Ns_per_m','c1_conditional_Ns_per_m','c2_fixed_Ns_per_m', ...
    'A_BW_N_per_m','beta','gamma','fit_rms_N'});
writetable(summary,fullfile(out_dir,'virtual_metal_rubber_parameter_recovery.csv'));

fig = figure('Color','w','Visible','off','Position',[80,80,1180,760]);
ax = axes(fig); hold(ax,'on');
colors = [0.12 0.31 0.53; 0.78 0.34 0.18; 0.11 0.48 0.43];
plot(ax,nan,nan,'--','Color',[0.50 0.55 0.59], ...
    'LineWidth',1.1,'DisplayName','Five-cycle mean');
for i = 1:3
    light = 0.52*colors(i,:) + 0.48*[1 1 1];
    plot(ax,plot_data{i}.x_mm,plot_data{i}.single_noisy, ...
        'Color',light,'LineStyle','--','LineWidth',1.0, ...
        'HandleVisibility','off');
    plot(ax,plot_data{i}.x_mm,plot_data{i}.fit, ...
        'Color',colors(i,:),'LineWidth',2.1, ...
        'DisplayName',sprintf('Branch %d: identified model',i));
end
xlim(ax,[-0.52,0.52]); grid(ax,'on'); box(ax,'off');
xlabel(ax,'Metal-rubber deformation x / mm');
ylabel(ax,'Incremental force F / N');
legend(ax,'Location','northwest','Box','off','FontSize',13);
set(ax,'FontName','Microsoft YaHei','FontSize',14, ...
    'LineWidth',0.85,'TickDir','out','GridColor',[0.70 0.75 0.79], ...
    'GridAlpha',0.25);
zoom_x = [0.40,0.50];
zoom_ax = axes(fig,'Position',[0.575,0.20,0.31,0.26], ...
    'Color','w','Box','on','FontName','Microsoft YaHei', ...
    'FontSize',12,'LineWidth',0.85); hold(zoom_ax,'on');
for i = 1:3
    light = 0.52*colors(i,:) + 0.48*[1 1 1];
    plot(zoom_ax,plot_data{i}.x_mm,plot_data{i}.single_noisy, ...
        'Color',light,'LineStyle','--','LineWidth',1.0);
    plot(zoom_ax,plot_data{i}.x_mm,plot_data{i}.fit, ...
        'Color',colors(i,:),'LineWidth',1.7);
end
xlim(zoom_ax,zoom_x);
xticks(zoom_ax,[0.40 0.45 0.50]);
xticklabels(zoom_ax,{'0.40','0.45','0.50'});
zoom_values = [];
for i = 1:3
    use = plot_data{i}.x_mm >= zoom_x(1) & ...
        plot_data{i}.x_mm <= zoom_x(2);
    zoom_values = [zoom_values;plot_data{i}.single_noisy(use); ...
        plot_data{i}.fit(use)]; %#ok<AGROW>
end
ylim(zoom_ax,[min(zoom_values)-0.3,max(zoom_values)+0.3]);
grid(zoom_ax,'on');
set(zoom_ax,'GridColor',[0.70 0.75 0.79],'GridAlpha',0.20);
title(zoom_ax,'0.40–0.50 mm detail','FontSize',12);
set(findall(fig,'Type','text'),'FontName','Microsoft YaHei');
mssp_exportgraphics(fig,fullfile(out_dir,'virtual_metal_rubber_three_branch_loops.png'), ...
    'Resolution',400);
mssp_exportgraphics(fig,fullfile(out_dir,'virtual_metal_rubber_three_branch_loops.pdf'), ...
    'ContentType','vector');
close(fig);

% Preload comparison uses the exact 460 N averaged cycle in the fit figure.
% In the current material law, preload changes k1 only. Therefore a
% conservative force increment changes loop slope but not ideal loop area.
preload_levels_N = [300,360,420,460,500,560,620];
preload_colors = [0.11 0.29 0.49; 0.20 0.46 0.69; 0.16 0.61 0.56; ...
    0.39 0.29 0.60; 0.72 0.56 0.20; 0.82 0.39 0.19; 0.67 0.16 0.25];
preload_styles = {'-','--','-.','-','--','-.','-'};
nominal_index = find(preload_levels_N == par.preload.reference(1),1);
for i = 1:3
    x_mm = plot_data{i}.x_mm;
    x_m = x_mm*1e-3;
    F_nominal = force_at_condition(true_parameters(i,:),data{2});
    F_nominal = F_nominal(data{2}.retain);
    F_observed = zeros(numel(x_mm),numel(preload_levels_N));
    F_model = zeros(size(F_observed));
    for p = 1:numel(preload_levels_N)
        F_model(:,p) = F_nominal + ...
            par.material.k1_preload_slope(i)* ...
            (preload_levels_N(p)-par.preload.reference(i))*x_m;
        if p == nominal_index
            F_observed(:,p) = plot_data{i}.single_noisy;
        else
            sigma = 0.16 + 0.006*abs(F_model(:,p));
            noise_cycles = sigma.*randn(numel(x_m),replicate_count);
            F_observed(:,p) = F_model(:,p) + ...
                mean(noise_cycles(:,1:display_cycle_count),2);
        end
    end
    assert(isequal(F_observed(:,nominal_index),plot_data{i}.single_noisy), ...
        'The 460 N cycle must match Fig. 5-1 exactly.');
    curve_table = table(x_mm,'VariableNames',{'displacement_mm'});
    for p = 1:numel(preload_levels_N)
        curve_table.(sprintf('P%d_noisy_N',preload_levels_N(p))) = F_observed(:,p);
        curve_table.(sprintf('P%d_model_N',preload_levels_N(p))) = F_model(:,p);
    end
    writetable(curve_table,fullfile(out_dir, ...
        sprintf('virtual_preload_hysteresis_branch%d.csv',i)));
    preload_fig = figure('Color','w','Visible','off','Position',[80,80,1020,690]);
    preload_ax = axes(preload_fig); hold(preload_ax,'on');
    for p = 1:numel(preload_levels_N)
        curve_width = 1.1;
        if p == nominal_index, curve_width = 1.55; end
        plot(preload_ax,x_mm,F_observed(:,p), ...
            'Color',preload_colors(p,:),'LineStyle',preload_styles{p}, ...
            'LineWidth',curve_width, ...
            'DisplayName',sprintf('%d N',preload_levels_N(p)));
    end
    xlim(preload_ax,[-0.52,0.52]); grid(preload_ax,'on'); box(preload_ax,'off');
    xlabel(preload_ax,'Metal-rubber deformation x / mm');
    ylabel(preload_ax,'Incremental force F / N');
    leg = legend(preload_ax,'Location','northwest','Box','off', ...
        'FontSize',13,'NumColumns',2);
    leg.Title.String = 'Preload';
    set(preload_ax,'FontName','Microsoft YaHei','FontSize',14, ...
        'LineWidth',0.85,'TickDir','out', ...
        'GridColor',[0.70 0.75 0.79],'GridAlpha',0.25);
    inset = axes(preload_fig,'Position',[0.575,0.20,0.31,0.26], ...
        'Color','w','Box','on','FontName','Microsoft YaHei', ...
        'FontSize',12,'LineWidth',0.85); hold(inset,'on');
    for p = 1:numel(preload_levels_N)
        curve_width = 1.1;
        if p == nominal_index, curve_width = 1.55; end
        plot(inset,x_mm,F_observed(:,p), ...
            'Color',preload_colors(p,:), ...
            'LineStyle',preload_styles{p},'LineWidth',curve_width);
    end
    inset_mask = x_mm >= zoom_x(1) & x_mm <= zoom_x(2);
    inset_data = F_observed(inset_mask,:);
    xlim(inset,zoom_x);
    xticks(inset,[0.40 0.45 0.50]);
    xticklabels(inset,{'0.40','0.45','0.50'});
    ylim(inset,[min(inset_data(:))-0.3,max(inset_data(:))+0.3]);
    grid(inset,'on');
    set(inset,'GridColor',[0.70 0.75 0.79],'GridAlpha',0.20);
    title(inset,'0.40–0.50 mm detail','FontSize',12);
    set(findall(preload_fig,'Type','text'),'FontName','Microsoft YaHei');
    mssp_exportgraphics(preload_fig,fullfile(out_dir, ...
        sprintf('virtual_preload_hysteresis_branch%d.png',i)),'Resolution',400);
    close(preload_fig);
end

disp(summary);

function residual = stacked_residual(theta,data,observations)
    residual = [];
    for j = 1:numel(data)
        F = force_at_condition(theta,data{j});
        residual = [residual;F(data{j}.retain)-observations{j}]; %#ok<AGROW>
    end
end

function F = force_at_condition(theta,condition)
    x = condition.x;
    v = condition.v;
    t = condition.t;
    h = zeros(size(x));
    A = theta(5); beta = theta(6); gamma = theta(7);
    for j = 1:numel(x)-1
        dt = t(j+1)-t(j);
        v1 = v(j);
        vmid = (v(j)+v(j+1))/2;
        v2 = v(j+1);
        q1 = h_rhs(h(j),v1,A,beta,gamma);
        q2 = h_rhs(h(j)+dt*q1/2,vmid,A,beta,gamma);
        q3 = h_rhs(h(j)+dt*q2/2,vmid,A,beta,gamma);
        q4 = h_rhs(h(j)+dt*q3,v2,A,beta,gamma);
        h(j+1) = h(j)+dt*(q1+2*q2+2*q3+q4)/6;
    end
    F = theta(1)*x + theta(2)*x.*abs(x) + theta(3)*x.^3 ...
        + theta(4)*v + h;
end

function value = h_rhs(h,v,A,beta,gamma)
    value = A*v - beta*abs(v)*h - gamma*v*abs(h);
end
