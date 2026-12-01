function benchmark = run_hinf_comparison()
% Reproducible full-state H-infinity feedback benchmark on the saved plant.
% Existing mechanical parameters, proposed coefficients and evaluation inputs stay fixed.
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'results');
load(fullfile(out,'reference_inputs.mat'),'reference');
old=reference; candidate=old.best.candidate; cfg=old.parameters;
opts=hinfstructOptions('Display','final','RandomStart',4,'MaxIter',300);
trials=struct([]);
for j=1:numel(cfg.voltage_penalty_grid)
 lambda=cfg.voltage_penalty_grid(j);
 Cz=[sqrtm(cfg.error_weight)*candidate.C;zeros(3,6)];
 Dz=[zeros(3);sqrt(lambda)*sqrtm(cfg.voltage_weight)];
 P=ss(candidate.Ad,[candidate.Bd candidate.Bu],[Cz;eye(6)],...
      [zeros(6,3) Dz;zeros(6,6)],candidate.sample_time);
 K0=tunableGain('HinfGain',-candidate.K_full);
 rng(240517+j,'twister');
 [Kt,gamma,info]=hinfstruct(P,K0,opts);
 K=-dcgain(getBlockValue(Kt,'HinfGain'));
 metric=local_frequency_metrics(candidate,K,zeros(size(old.best.fir_weight)),cfg.validation_frequency,cfg);
 score=metric.cost+2e3*max(metric.voltage_rms-1,0)^2+1e5*max(metric.spectral_radius-.995,0)^2;
 trials(j).lambda=lambda; trials(j).gain=K; trials(j).gamma=gamma;
 trials(j).info=info;trials(j).metric=metric;trials(j).score=score;
 fprintf('TRIAL lambda=%.6g gamma=%.9g cost=%.9g attenuation=%.5f rho=%.9g score=%.9g\n',lambda,gamma,metric.cost,10*log10(old.frequency_metric(1).output_energy/metric.output_energy),metric.spectral_radius,score);
end
[~,chosen]=min([trials.score]); h=trials(chosen);
controller_names={'Passive','Decentralized LQR','Full MIMO LQR','H-infinity feedback','Structured FIR'};
controller_K={old.controller_K{1:3},h.gain,old.controller_K{end}};
zero=zeros(size(old.best.fir_weight));
controller_W={zero,zero,zero,zero,old.best.fir_weight};
for j=1:5
 frequency_metric(j)=local_frequency_metrics(candidate,controller_K{j},controller_W{j},cfg.validation_frequency,cfg);
end
rng(cfg.random_seed,'twister');
time_result=local_time_comparison(candidate,controller_K,controller_W,controller_names,cfg);
assert(isequal(time_result.reference,old.time.reference),'Reference changed');
reference_indices=[1 2 3 4];new_indices=[1 2 3 5];
for k=1:4
 assert(max(abs(time_result.output(:,:,new_indices(k))-old.time.output(:,:,reference_indices(k))),[],'all')<1e-12,'Saved response mismatch');
end
robust_result=local_robust_validation(candidate,controller_K,controller_W,controller_names,cfg);
summary=local_build_summary(controller_names,frequency_metric,time_result,robust_result);
benchmark=struct('parameters',cfg,'candidate',candidate,'best',old.best,'trials',trials,'chosen',chosen,'hinf',h,...
 'controller_names',{controller_names},'controller_K',{controller_K},'controller_W',{controller_W},...
 'frequency_metric',frequency_metric,'time',time_result,'robust',robust_result,'summary',summary);
assert(all(isfinite(summary{:,2:end}),'all'));
assert(all(robust_result.radius(:)<1),'Unstable sampled loop');
save(fullfile(out,'comparison_results.mat'),'benchmark','-v7');
writetable(summary,fullfile(out,'method_comparison.csv'));
facts=struct('chosen',chosen,'lambda',h.lambda,'gamma',h.gamma,'gain',h.gain,...
 'trial_lambda',[trials.lambda],'trial_gamma',[trials.gamma],'trial_score',[trials.score],...
 'summary',table2struct(summary),'robust_gain_percent',100*(robust_result.cost(:,4)-robust_result.cost(:,5))./robust_result.cost(:,4),...
 'uncertainty',robust_result.uncertainty,'robust_cost',robust_result.cost,'robust_radius',robust_result.radius);
fid=fopen(fullfile(out,'facts.json'),'w');fprintf(fid,'%s',jsonencode(facts));fclose(fid);
disp(summary);
end

function metric = local_frequency_metrics(candidate, feedback_gain, fir_weight, frequency, cfg) % 按式（74）至式（75）评价冻结控制器的频域误差与电压代价。
A_closed = candidate.Ad - candidate.Bu * feedback_gain; % 构造当前冻结反馈闭环状态矩阵。
point_count = numel(frequency); % 统计评价频率点数量以预分配频谱结果。
output_singular = zeros(1, point_count); % 预分配基础扰动到任务误差的最大奇异值谱。
voltage_singular = zeros(1, point_count); % 预分配基础扰动到模态电压的最大奇异值谱。
output_energy_density = zeros(1, point_count); % 预分配式（75）输出谱迹密度。
voltage_energy_density = zeros(1, point_count); % 预分配式（75）电压谱迹密度。
tap_count = size(fir_weight, 3); % 读取当前块 FIR 的实际抽头数。
for frequency_index = 1:point_count % 逐个留出频率点计算完整闭环传递矩阵。
    z = exp(1i * 2.0 * pi * frequency(frequency_index) * candidate.sample_time); % 将当前频率映射到离散单位圆。
    fir_response = zeros(3); % 初始化当前频率的三乘三块 FIR 频率响应。
    for tap_index = 1:tap_count % 逐个抽头累加因果块 FIR 的复指数响应。
        fir_response = fir_response + fir_weight(:, :, tap_index) * z^(-(tap_index - 1)); % 累加当前抽头的矩阵系数与单位延迟相位。
    end % 结束块 FIR 频率响应累加循环。
    resolvent = (z * eye(6) - A_closed) \ eye(6); % 计算当前频率的冻结闭环状态预解算子。
    state_transfer = resolvent * (candidate.Bd + candidate.Bu * fir_response); % 计算基础扰动到模态状态的总闭环传递矩阵。
    output_transfer = candidate.C * state_transfer; % 计算基础扰动到归一化任务误差的完整闭环传递矩阵。
    voltage_transfer = -feedback_gain * state_transfer + fir_response; % 计算基础扰动到归一化模态电压的完整闭环传递矩阵。
    output_singular(frequency_index) = max(svd(output_transfer)); % 保存当前频率最坏扰动方向的任务误差增益。
    voltage_singular(frequency_index) = max(svd(voltage_transfer)); % 保存当前频率最坏扰动方向的控制电压增益。
    output_energy_density(frequency_index) = real(trace(cfg.error_weight * output_transfer * conj(output_transfer.'))); % 按式（75）用显式共轭转置计算单位白谱扰动下的输出加权谱迹。
    voltage_energy_density(frequency_index) = real(trace(cfg.voltage_weight * voltage_transfer * conj(voltage_transfer.'))); % 按式（75）用显式共轭转置计算单位白谱扰动下的电压加权谱迹。
end % 结束留出频带性能积分循环。
output_energy = trapz(frequency, output_energy_density) / max(frequency(end) - frequency(1), eps); % 对频率归一化积分得到宽带输出二阶能量。
voltage_energy = trapz(frequency, voltage_energy_density) / max(frequency(end) - frequency(1), eps); % 对频率归一化积分得到宽带电压二阶能量。
metric.frequency = frequency; % 保存留出频率坐标。
metric.output_singular = output_singular; % 保存最坏方向任务误差奇异值谱。
metric.voltage_singular = voltage_singular; % 保存最坏方向控制电压奇异值谱。
metric.output_energy_density = output_energy_density; % 保存任务误差谱迹密度。
metric.voltage_energy_density = voltage_energy_density; % 保存控制电压谱迹密度。
metric.output_energy = output_energy; % 保存宽带输出加权能量。
metric.voltage_energy = voltage_energy; % 保存宽带电压加权能量。
metric.voltage_rms = sqrt(voltage_energy / 3.0); % 将三通道电压能量转换为平均归一化均方根指标。
metric.peak_output = max(output_singular); % 保存目标频带最坏输出奇异增益峰值。
metric.cost = output_energy + 1.0e-3 * voltage_energy; % 保存统一报告使用的误差与电压复合目标。
metric.spectral_radius = max(abs(eig(A_closed))); % 保存冻结反馈闭环的离散谱半径稳定裕度指标。
end % 结束冻结频域性能评价函数。

function time_result = local_time_comparison(candidate, controller_K, controller_W, controller_names, cfg) % 在相同多轴宽带输入下执行五种方法的时域公平比较。
sample_count = round(cfg.time_duration * cfg.sample_rate) + 1; % 根据仿真时长和采样率计算离散样本数量。
time = (0:sample_count - 1).' / cfg.sample_rate; % 生成离散时域坐标列向量。
reference = zeros(3, sample_count); % 初始化三路归一化上游基础加速度参考。
frequency_set = [3.2, 6.8, 11.5, 17.4, 26.0, 37.0]; % 设置覆盖多个模态与隔振频带的公共多正弦频率集合。
for reference_index = 1:3 % 逐路生成相位错开的宽带上游参考。
    for tone_index = 1:numel(frequency_set) % 逐个频率分量合成可重复多正弦扰动。
        phase = 0.37 * reference_index * tone_index + 0.19 * tone_index^2; % 使用确定性非共相相位减少周期峰值叠加。
        reference(reference_index, :) = reference(reference_index, :) + sin(2.0 * pi * frequency_set(tone_index) * time.' + phase) / sqrt(numel(frequency_set)); % 累加当前归一化频率分量。
    end % 结束当前参考通道的多正弦合成循环。
end % 结束三路参考生成循环。
reference = reference + 0.10 * filter(1.0, [1.0, -0.88], randn(size(reference))) / sqrt(1.0 / (1.0 - 0.88^2)); % 叠加相同种子下的低幅有色宽带随机扰动。
method_count = numel(controller_names); % 统计需要对比的控制方法数量。
output = zeros(3, sample_count, method_count); % 预分配全部方法的归一化任务误差时程。
voltage = zeros(3, sample_count, method_count); % 预分配全部方法的归一化模态电压时程。
rms_weighted = zeros(method_count, 1); % 预分配剔除预热段后的加权误差均方根。
voltage_rms = zeros(method_count, 1); % 预分配剔除预热段后的归一化电压均方根。
peak_voltage = zeros(method_count, 1); % 预分配每种方法的最大物理电压。
warmup_index = max(1, round(cfg.time_warmup * cfg.sample_rate)); % 将预热时间转换为统计起点样本索引。
for method_index = 1:method_count % 逐种方法在完全相同的离散模型与参考序列上仿真。
    state = zeros(6, 1); % 将当前方法的模态位姿速度状态初始化为零。
    reference_history = zeros(3, cfg.fir_length); % 初始化块 FIR 所需的三路参考历史缓存。
    for sample_index = 1:sample_count % 逐采样时刻推进冻结反馈与块 FIR 闭环状态。
        reference_history = [reference(:, sample_index), reference_history(:, 1:end - 1)]; % 将当前上游参考移入 FIR 延迟线首列。
        feedforward_voltage = zeros(3, 1); % 初始化当前时刻三路归一化模态前馈电压。
        for tap_index = 1:cfg.fir_length % 逐抽头计算式（51）的完整三参考三执行器控制指令。
            feedforward_voltage = feedforward_voltage + controller_W{method_index}(:, :, tap_index) * reference_history(:, tap_index); % 累加当前抽头对三路参考的完整块矩阵映射。
        end % 结束当前时刻块 FIR 卷积循环。
        command = -controller_K{method_index} * state + feedforward_voltage; % 合成冻结反馈电压与上游参考前馈电压。
        physical_command = candidate.voltage_transform * command; % 将当前归一化模态指令变换为三根压电堆物理电压。
        physical_command = min(max(physical_command, -cfg.maximum_voltage), cfg.maximum_voltage); % 对每根物理压电堆逐通道实施严格电压饱和限制。
        command = candidate.voltage_transform \ physical_command; % 将饱和后的物理电压反变换为实际施加的归一化模态指令。
        output(:, sample_index, method_index) = candidate.C * state; % 保存当前采样时刻的归一化任务误差。
        voltage(:, sample_index, method_index) = command; % 保存当前采样时刻的归一化模态电压指令。
        state = candidate.Ad * state + candidate.Bu * command + candidate.Bd * reference(:, sample_index); % 用精确离散模型推进到下一采样时刻。
    end % 结束当前方法的离散时域仿真循环。
    evaluation_output = output(:, warmup_index:end, method_index); % 截取剔除初始过渡后的任务误差时程。
    evaluation_voltage = voltage(:, warmup_index:end, method_index); % 截取剔除初始过渡后的模态电压时程。
    weighted_output = sqrtm(cfg.error_weight) * evaluation_output; % 对三个模态误差施加与频域一致的任务权重。
    rms_weighted(method_index) = sqrt(mean(weighted_output(:).^2)); % 计算当前方法的综合加权误差均方根。
    voltage_rms(method_index) = sqrt(mean(evaluation_voltage(:).^2)); % 计算当前方法的归一化电压均方根。
    physical_voltage = candidate.voltage_transform * evaluation_voltage; % 将归一化模态电压还原为三根压电堆物理电压。
    peak_voltage(method_index) = max(abs(physical_voltage(:))); % 计算当前方法的最大物理驱动电压。
end % 结束全部方法时域仿真循环。
time_result.time = time; % 保存时域坐标。
time_result.reference = reference; % 保存三路统一上游基础加速度参考。
time_result.output = output; % 保存全部方法的归一化任务误差时程。
time_result.voltage = voltage; % 保存全部方法的归一化模态电压时程。
time_result.rms_weighted = rms_weighted; % 保存全部方法的加权误差均方根。
time_result.voltage_rms = voltage_rms; % 保存全部方法的归一化电压均方根。
time_result.peak_voltage = peak_voltage; % 保存全部方法的最大物理电压。
time_result.attenuation_db = 20.0 * log10(rms_weighted(1) ./ max(rms_weighted, realmin)); % 保存相对被动系统的时域均方根衰减分贝数。
end % 结束统一宽带时域比较函数。

function robust = local_robust_validation(candidate, controller_K, controller_W, controller_names, cfg) % 在明确假定范围内执行式（77）的参数扰动鲁棒评价。
sample_count = cfg.robust_sample_count; % 读取确定性低差异参数扰动样本数。
method_count = numel(controller_names); % 统计需要鲁棒评价的控制方法数量。
cost = zeros(sample_count, method_count); % 预分配各扰动样本与方法的宽带复合目标。
radius = zeros(sample_count, method_count); % 预分配各扰动样本与方法的冻结闭环谱半径。
uncertainty = zeros(sample_count, 3); % 预分配质量刚度作动增益三类相对扰动坐标。
for sample_index = 1:sample_count % 逐个确定性低差异样本构造物理参数扰动模型。
    uncertainty(sample_index, 1) = cfg.robust_mass_fraction * sin(sample_index * sqrt(2.0)); % 生成质量惯量相对扰动坐标。
    uncertainty(sample_index, 2) = cfg.robust_stiffness_fraction * sin(sample_index * sqrt(3.0) + 0.7); % 生成任务刚度相对扰动坐标。
    uncertainty(sample_index, 3) = cfg.robust_actuator_fraction * sin(sample_index * sqrt(5.0) + 1.1); % 生成压电有效增益相对扰动坐标。
    uncertain_model = candidate.model; % 复制最优预紧工作点的物理线性模型。
    uncertain_model.M = (1.0 + uncertainty(sample_index, 1)) * uncertain_model.M; % 按当前样本缩放质量与惯量矩阵。
    uncertain_model.K = (1.0 + uncertainty(sample_index, 2)) * uncertain_model.K; % 按当前样本缩放任务空间刚度矩阵。
    uncertain_model.Bu = (1.0 + uncertainty(sample_index, 3)) * uncertain_model.Bu; % 按当前样本缩放物理压电广义力增益。
    uncertain_candidate = local_prepare_candidate_with_fixed_transform(uncertain_model, candidate); % 使用名义控制器坐标变换恢复实际扰动离散模型。
    for method_index = 1:method_count % 逐种控制方法评价当前物理参数扰动样本。
        metric = local_frequency_metrics(uncertain_candidate, controller_K{method_index}, controller_W{method_index}, cfg.validation_frequency, cfg); % 计算当前样本的留出频带性能与稳定性。
        cost(sample_index, method_index) = metric.cost; % 保存当前样本当前方法的复合性能目标。
        radius(sample_index, method_index) = metric.spectral_radius; % 保存当前样本当前方法的闭环谱半径。
    end % 结束当前扰动样本的方法循环。
end % 结束全部物理参数扰动样本循环。
robust.uncertainty = uncertainty; % 保存质量刚度作动三维扰动坐标。
robust.cost = cost; % 保存全部鲁棒样本的复合性能目标。
robust.radius = radius; % 保存全部鲁棒样本的闭环谱半径。
robust.median_cost = median(cost, 1).'; % 保存各方法在扰动集上的中位复合目标。
robust.worst_cost = max(cost, [], 1).'; % 保存各方法在假定不确定集合上的最坏复合目标。
robust.stable_fraction = mean(radius < 1.0, 1).'; % 保存各方法在扰动样本中的 Schur 稳定比例。
end % 结束参数扰动鲁棒评价函数。

function uncertain = local_prepare_candidate_with_fixed_transform(model, nominal) % 用名义模态尺度变换构造参数扰动后的实际离散模型。
zero3 = zeros(3); % 构造三乘三零块以组装扰动连续状态模型。
eye3 = eye(3); % 构造三乘三单位块以组装扰动连续状态模型。
A_continuous = [zero3, eye3; -model.M \ model.K, -model.M \ model.C]; % 用扰动质量刚度阻尼矩阵构造连续状态矩阵。
B_voltage = [zero3; model.M \ model.Bu]; % 用扰动作动增益构造物理电压输入矩阵。
B_disturbance = [zero3; -eye3]; % 保持相对坐标基础加速度输入结构不变。
[A_discrete, B_combined] = local_zoh(A_continuous, [B_voltage, B_disturbance], nominal.sample_time); % 对扰动模型执行相同采样周期的精确零阶保持离散化。
uncertain = nominal; % 复制名义候选中的坐标变换与报告字段。
uncertain.Ad = nominal.state_transform \ (A_discrete * nominal.state_transform); % 用名义状态尺度变换实际扰动状态矩阵。
uncertain.Bu = nominal.state_transform \ (B_combined(:, 1:3) * nominal.voltage_transform); % 用名义电压变换实际扰动作动输入矩阵。
uncertain.Bd = nominal.state_transform \ (B_combined(:, 4:6) * nominal.disturbance_transform); % 用名义扰动尺度变换实际基础输入矩阵。
end % 结束固定坐标下的扰动候选模型构造函数。

function summary = local_build_summary(names, frequency_metric, time_result, robust_result) % 生成适合论文表格和 CSV 导出的统一指标汇总表。
method_count = numel(names); % 统计控制方法数量。
frequency_cost = zeros(method_count, 1); % 预分配留出频带复合目标列。
frequency_attenuation = zeros(method_count, 1); % 预分配相对被动频域衰减列。
spectral_radius = zeros(method_count, 1); % 预分配冻结闭环谱半径列。
for method_index = 1:method_count % 逐种方法从频域指标结构中提取标量摘要。
    frequency_cost(method_index) = frequency_metric(method_index).cost; % 提取当前方法的留出频带复合目标。
    frequency_attenuation(method_index) = 10.0 * log10(frequency_metric(1).output_energy / max(frequency_metric(method_index).output_energy, realmin)); % 计算当前方法相对被动系统的输出能量衰减。
    spectral_radius(method_index) = frequency_metric(method_index).spectral_radius; % 提取当前方法冻结反馈闭环谱半径。
end % 结束频域标量摘要提取循环。
summary = table(string(names(:)), frequency_cost, frequency_attenuation, time_result.rms_weighted, time_result.attenuation_db, time_result.peak_voltage, robust_result.median_cost, robust_result.worst_cost, robust_result.stable_fraction, spectral_radius, 'VariableNames', {'Method', 'FrequencyCost', 'FrequencyAttenuation_dB', 'TimeWeightedRMS', 'TimeAttenuation_dB', 'PeakVoltage_V', 'RobustMedianCost', 'RobustWorstCost', 'RobustStableFraction', 'SpectralRadius'}); % 组装包含性能约束与鲁棒性的完整对比表。
end % 结束控制方法汇总表构造函数。

function [Ad, Bd] = local_zoh(A, B, sample_time) % 用增广矩阵指数执行连续模型的精确零阶保持离散化。
state_count = size(A, 1); % 读取连续状态维数。
input_count = size(B, 2); % 读取连续输入维数。
augmented = [A, B; zeros(input_count, state_count + input_count)]; % 构造同时产生离散状态和输入矩阵的增广连续生成矩阵。
transition = expm(augmented * sample_time); % 对增广生成矩阵计算一个采样周期的矩阵指数。
Ad = transition(1:state_count, 1:state_count); % 提取精确零阶保持离散状态转移矩阵。
Bd = transition(1:state_count, state_count + 1:end); % 提取精确零阶保持离散输入矩阵。
end % 结束精确零阶保持离散化函数。

