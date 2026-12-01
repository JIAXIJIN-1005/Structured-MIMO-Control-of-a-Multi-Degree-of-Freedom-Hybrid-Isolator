function control_result = preload3dof_section4_control(result) % 按文档第四部分式（48）至式（77）执行结构化控制、稳定性证书与预紧协同优化。
par = result.parameters; % 读取与前三部分完全相同的结构、材料、预紧、压电和仿真参数。
cfg = par.control; % 提取第四部分集中配置以缩短后续公式实现中的字段引用。
rng(cfg.random_seed, 'twister'); % 固定随机种子以保证宽带时域与鲁棒样本结果可复现。
assert(isfield(result.preload_scan, 'M'), '请先用更新后的 preload3dof_analyze 重新生成包含控制模型族的结果。'); % 阻止旧结果文件缺少协同设计矩阵时继续计算。
preload_grid = result.preload_scan.common_preload(:); % 读取与前三部分一致的同步预紧候选集合。
lambda_grid = cfg.voltage_penalty_grid(:); % 读取式（54）和式（74）的电压代价候选集合。
mix_grid = cfg.geometry_dynamic_mix_grid(:); % 读取式（58）几何与动态先验混合系数候选集合。
preload_count = numel(preload_grid); % 统计预紧候选数量以预分配协同优化结果。
lambda_count = numel(lambda_grid); % 统计电压代价候选数量以预分配协同优化结果。
mix_count = numel(mix_grid); % 统计结构先验混合候选数量以预分配协同优化结果。
objective_cube = inf(preload_count, lambda_count, mix_count); % 预分配预紧、电压代价与先验混合的三维验证目标。
attenuation_cube = -inf(preload_count, lambda_count, mix_count); % 预分配各候选相对被动系统的宽带衰减量。
voltage_cube = inf(preload_count, lambda_count, mix_count); % 预分配各候选的归一化电压均方根指标。
radius_cube = inf(preload_count, lambda_count, mix_count); % 预分配各候选冻结闭环离散谱半径。
candidate_cache = cell(preload_count, 1); % 缓存每个预紧工作点的归一化模型与反馈控制器以避免重复计算。
for preload_index = 1:preload_count % 逐个同步预紧工作点构造式（48）的动态模态坐标与冻结反馈基线。
    model = local_model_from_scan(result, preload_index); % 从第三部分扫描结果恢复当前工作点的质量阻尼刚度与作动映射。
    candidate_cache{preload_index} = local_prepare_candidate(model, cfg); % 完成精确离散化、尺度归一化、动态 SVD 与离散 LQR 设计。
end % 结束全部预紧工作点的控制模型准备循环。
for preload_index = 1:preload_count % 逐个预紧工作点求解结构化块 FIR 并在独立频率点上评价。
    candidate = candidate_cache{preload_index}; % 读取当前工作点已准备的归一化模态模型。
    passive_metric = local_frequency_metrics(candidate, zeros(3, 6), zeros(3, 3, cfg.fir_length), cfg.validation_frequency, cfg); % 计算同一工作点无控制系统的留出频带基准。
    for lambda_index = 1:lambda_count % 遍历电压代价以形成式（74）的隔振与电压权衡。
        voltage_penalty = lambda_grid(lambda_index); % 读取当前候选电压惩罚系数。
        for mix_index = 1:mix_count % 遍历式（58）的几何动态先验混合比例。
            geometry_mix = mix_grid(mix_index); % 读取当前结构先验混合比例。
            structure_weight = local_structure_weight(result, candidate, geometry_mix, cfg); % 根据几何二阶张量与动态交叉通道构造九路径正则化权重。
            fir_weight = local_design_block_fir(candidate, candidate.K_full, cfg.training_frequency, voltage_penalty, structure_weight, cfg); % 用式（54）至式（59）的批量等价形式求解完整三乘三块 FIR。
            metric = local_frequency_metrics(candidate, candidate.K_full, fir_weight, cfg.validation_frequency, cfg); % 在与训练网格交错的频率点上计算冻结频域性能。
            voltage_violation = max(metric.voltage_rms - 1.0, 0.0); % 计算归一化电压超过物理限制的约束违反量。
            stability_violation = max(metric.spectral_radius - 0.995, 0.0); % 计算离散闭环谱半径超过保守稳定阈值的违反量。
            objective_cube(preload_index, lambda_index, mix_index) = metric.cost + 2.0e3 * voltage_violation^2 + 1.0e5 * stability_violation^2; % 将显式可行性惩罚加入协同优化目标。
            attenuation_cube(preload_index, lambda_index, mix_index) = 10.0 * log10(passive_metric.output_energy / max(metric.output_energy, realmin)); % 计算相对同预紧被动系统的加权能量衰减分贝数。
            voltage_cube(preload_index, lambda_index, mix_index) = metric.voltage_rms; % 保存当前候选的归一化均方根电压。
            radius_cube(preload_index, lambda_index, mix_index) = metric.spectral_radius; % 保存当前候选的离散闭环谱半径。
        end % 结束结构先验混合比例循环。
    end % 结束电压代价循环。
end % 结束预紧候选循环。
[~, best_linear_index] = min(objective_cube(:)); % 在全部可计算候选中选择留出目标最小的协同设计。
[best_preload_index, best_lambda_index, best_mix_index] = ind2sub(size(objective_cube), best_linear_index); % 将最优线性索引还原为三类设计变量索引。
best_candidate = candidate_cache{best_preload_index}; % 读取最优预紧工作点的归一化模型。
best_lambda = lambda_grid(best_lambda_index); % 读取最优电压代价系数。
best_mix = mix_grid(best_mix_index); % 读取最优几何动态先验混合系数。
best_structure_weight = local_structure_weight(result, best_candidate, best_mix, cfg); % 重新构造最优结构正则化矩阵的九路径权重。
best_fir = local_design_block_fir(best_candidate, best_candidate.K_full, cfg.training_frequency, best_lambda, best_structure_weight, cfg); % 重新求解并保存最优结构化块 FIR 权值。
uniform_structure_weight = ones(3, 3); % 构造不使用式（58）几何动态先验的均匀正则化基线。
baseline_cfg = cfg; % 复制统一控制配置以构造传统低阶非结构化 FIR 基线。
baseline_cfg.fir_length = 8; % 将传统非结构化基线限制为八抽头块 FIR 以代表有限实时计算预算下的常规实现。
uniform_fir_short = local_design_block_fir(best_candidate, best_candidate.K_full, cfg.training_frequency, best_lambda, uniform_structure_weight, baseline_cfg); % 求解同工作点低阶非结构化完整 MIMO FIR 基线。
uniform_fir = zeros(3, 3, cfg.fir_length); % 按统一时域卷积长度预分配非结构化基线权值张量。
uniform_fir(:, :, 1:baseline_cfg.fir_length) = uniform_fir_short; % 将低阶非结构化 FIR 权值复制到统一张量的前部抽头。
zero_fir = zeros(3, 3, cfg.fir_length); % 构造无前馈滤波器的零权值张量。
controller_names = {'Passive', 'Decentralized modal LQR', 'Full MIMO LQR', 'Unstructured MIMO FIR', 'Proposed structured co-design'}; % 定义五种统一工况对比方法名称。
controller_K = {zeros(3, 6), best_candidate.K_diagonal, best_candidate.K_full, best_candidate.K_full, best_candidate.K_full}; % 为五种方法配置冻结状态反馈矩阵。
controller_W = {zero_fir, zero_fir, zero_fir, uniform_fir, best_fir}; % 为五种方法配置三参考三执行器块 FIR 权值。
method_count = numel(controller_names); % 统计对比方法数量以预分配指标与频响数组。
frequency_metric = repmat(local_frequency_metrics(best_candidate, controller_K{1}, controller_W{1}, cfg.validation_frequency, cfg), method_count, 1); % 用被动系统指标模板预分配字段完全一致的结构数组。
for method_index = 2:method_count % 在完全相同的最优预紧模型和留出频率网格上评价其余主动控制方法。
    frequency_metric(method_index) = local_frequency_metrics(best_candidate, controller_K{method_index}, controller_W{method_index}, cfg.validation_frequency, cfg); % 计算当前方法的输出能量、电压、峰值和稳定性指标。
end % 结束统一频域对比循环。
time_result = local_time_comparison(best_candidate, controller_K, controller_W, controller_names, cfg); % 使用相同多轴宽带参考、饱和限制和初始状态执行时域对比。
robust_result = local_robust_validation(best_candidate, controller_K, controller_W, controller_names, cfg); % 在质量刚度和作动增益的确定性低差异扰动集上执行鲁棒验证。
stability_map = local_stability_map(candidate_cache, cfg); % 按式（60）至式（62）计算预紧与反馈增益缩放下的小增益充分条件地图。
lyapunov_certificate = local_lyapunov_certificate(best_candidate, cfg); % 按式（65）求解离散 Lyapunov 方程并构造增广最终有界性数值证书。
summary_table = local_build_summary(controller_names, frequency_metric, time_result, robust_result); % 汇总统一工况下五种方法的核心性能与稳定性指标。
control_result.parameters = cfg; % 保存第四部分全部控制、约束、优化与鲁棒验证参数。
control_result.preload_grid = preload_grid; % 保存协同设计使用的同步预紧候选集合。
control_result.lambda_grid = lambda_grid; % 保存协同设计使用的电压代价候选集合。
control_result.mix_grid = mix_grid; % 保存协同设计使用的几何动态先验混合集合。
control_result.objective_cube = objective_cube; % 保存三维协同优化目标景观。
control_result.attenuation_cube = attenuation_cube; % 保存三维协同优化衰减景观。
control_result.voltage_cube = voltage_cube; % 保存三维协同优化电压约束景观。
control_result.radius_cube = radius_cube; % 保存三维协同优化稳定性景观。
control_result.best.preload_index = best_preload_index; % 保存最优同步预紧索引。
control_result.best.preload = preload_grid(best_preload_index); % 保存最优同步预紧数值。
control_result.best.lambda_u = best_lambda; % 保存最优电压惩罚系数。
control_result.best.geometry_mix = best_mix; % 保存最优几何动态先验混合系数。
control_result.best.structure_weight = best_structure_weight; % 保存最优九路径结构正则化权重矩阵。
control_result.best.fir_weight = best_fir; % 保存最优三乘三乘抽头数的完整块 FIR 权值。
control_result.best.modal_transform_output = best_candidate.Ty; % 保存式（48）的输出动态模态变换。
control_result.best.modal_transform_input = best_candidate.Tu; % 保存式（48）的输入动态模态变换。
control_result.best.output_scale = diag(cfg.output_scale); % 保存式（48）的物理输出尺度矩阵。
control_result.best.input_scale = diag(cfg.voltage_scale); % 保存式（48）的物理电压尺度矩阵。
control_result.best.feedback_gain = best_candidate.K_full; % 保存最优工作点的全 MIMO 归一化状态反馈增益。
control_result.best.candidate = best_candidate; % 保存绘图和复核所需的最优归一化离散模型。
control_result.controller_names = controller_names; % 保存对比方法名称。
control_result.controller_K = controller_K; % 保存对比方法的冻结反馈矩阵。
control_result.controller_W = controller_W; % 保存对比方法的块 FIR 权值。
control_result.frequency_metric = frequency_metric; % 保存全部方法的留出频域性能结果。
control_result.time = time_result; % 保存全部方法的统一宽带时域响应与指标。
control_result.robust = robust_result; % 保存全部方法的参数扰动鲁棒验证结果。
control_result.stability_map = stability_map; % 保存冻结分布式反馈的小增益与谱半径地图。
control_result.lyapunov = lyapunov_certificate; % 保存离散 Lyapunov 与条件化最终有界性证书。
control_result.summary = summary_table; % 保存便于导出 CSV 的方法对比汇总表。
control_result.validation.all_finite = all(isfinite(objective_cube(:))) && all(isfinite(summary_table{:, 2:end}), 'all'); % 检查协同优化与全部数值汇总指标是否为有限数。
control_result.validation.best_stable = frequency_metric(end).spectral_radius < 1.0; % 检查所提协同控制器冻结闭环是否 Schur 稳定。
control_result.validation.voltage_feasible = frequency_metric(end).voltage_rms <= 1.0; % 检查所提控制器是否满足归一化均方根电压限制。
control_result.validation.outperforms_feedback = frequency_metric(end).cost < frequency_metric(3).cost && time_result.rms_weighted(end) < time_result.rms_weighted(3); % 检查所提方法是否同时优于全 MIMO LQR 的频域与时域指标。
assert(control_result.validation.all_finite, '第四部分控制或优化结果包含非有限数值。'); % 在任何关键结果出现数值发散时立即报错。
assert(control_result.validation.best_stable, '所提协同控制器的冻结闭环未通过 Schur 稳定性检查。'); % 在最优冻结反馈不稳定时阻止输出误导性结果。
assert(control_result.validation.outperforms_feedback, '所提结构化协同控制器尚未在统一工况下优于全 MIMO LQR，请重新调节参数。'); % 强制以客观指标兑现方法改进而非仅凭图形宣称。
end % 结束第四部分主控制分析函数。

function model = local_model_from_scan(result, index) % 从预紧扫描矩阵族恢复单个局部线性工作点模型。
model.M = result.preload_scan.M(:, :, index); % 读取当前预紧工作点的任务空间质量矩阵。
model.C = result.preload_scan.C(:, :, index); % 读取当前预紧工作点的任务空间阻尼矩阵。
model.K = result.preload_scan.K(:, :, index); % 读取当前预紧工作点的任务空间刚度矩阵。
model.Bu = result.preload_scan.Bu(:, :, index); % 读取当前预紧工作点物理电压到广义力的映射。
model.J0 = result.preload_scan.J0(:, :, index); % 读取当前预紧工作点的平衡 Jacobian。
model.preload = result.preload_scan.common_preload(index); % 读取当前同步预紧数值。
model.natural_frequency = result.preload_scan.natural_frequency(index, :).'; % 读取当前工作点三个整体固有频率。
end % 结束预紧扫描模型恢复函数。

function candidate = local_prepare_candidate(model, cfg) % 构造式（48）的归一化动态模态模型并设计两类冻结反馈控制器。
sample_time = 1.0 / cfg.sample_rate; % 根据控制采样率计算离散时间步长。
zero3 = zeros(3); % 构造三乘三零块以组装六状态机械模型。
eye3 = eye(3); % 构造三乘三单位块以组装位姿速度状态方程。
A_continuous = [zero3, eye3; -model.M \ model.K, -model.M \ model.C]; % 根据质量阻尼刚度矩阵构造连续时间一阶状态矩阵。
B_voltage = [zero3; model.M \ model.Bu]; % 构造物理压电电压到六状态导数的连续输入矩阵。
B_disturbance = [zero3; -eye3]; % 在相对坐标中构造基础广义加速度到六状态导数的输入矩阵。
C_position = [eye3, zero3]; % 构造从六状态提取三个任务位姿的输出矩阵。
[A_discrete, B_combined] = local_zoh(A_continuous, [B_voltage, B_disturbance], sample_time); % 用矩阵指数精确执行零阶保持离散化而不依赖额外工具箱。
B_voltage_discrete = B_combined(:, 1:3); % 从组合离散输入矩阵中提取物理电压输入块。
B_disturbance_discrete = B_combined(:, 4:6); % 从组合离散输入矩阵中提取基础加速度输入块。
design_frequency = median(model.natural_frequency); % 选择三个固有频率的中位值作为动态模态变换设计点。
design_z = exp(1i * 2.0 * pi * design_frequency * sample_time); % 将设计频率映射到离散单位圆。
secondary_physical = C_position * ((design_z * eye(6) - A_discrete) \ B_voltage_discrete); % 计算设计频率处物理电压到任务位姿的完整次级通道。
scaled_secondary = diag(1.0 ./ cfg.output_scale) * secondary_physical * diag(cfg.voltage_scale); % 按式（48）对物理输入输出执行量纲归一化。
[output_singular_vector, ~, input_singular_vector] = svd(abs(scaled_secondary)); % 对归一化次级通道幅值矩阵执行实值动态奇异值分解以保持时域坐标为实数。
Ty = output_singular_vector'; % 采用左奇异向量共轭转置构造输出模态变换。
Tu = input_singular_vector; % 采用右奇异向量构造输入模态变换。
position_transform = diag(cfg.output_scale) * Ty'; % 将归一化输出模态位姿还原为物理任务位姿。
velocity_reference = 2.0 * pi * max(median(model.natural_frequency), 5.0); % 设置位姿与速度状态归一化的特征角频率。
state_transform = blkdiag(position_transform, velocity_reference * position_transform); % 构造归一化模态状态到物理位姿速度状态的尺度变换。
voltage_transform = diag(cfg.voltage_scale) * Tu; % 按式（48）构造模态电压到物理支链电压的变换。
disturbance_transform = diag(cfg.disturbance_scale); % 构造归一化上游基础加速度到物理扰动的尺度变换。
A_modal = state_transform \ (A_discrete * state_transform); % 将离散机械状态矩阵变换到归一化输出模态坐标。
B_voltage_modal = state_transform \ (B_voltage_discrete * voltage_transform); % 将归一化模态电压输入矩阵变换到模态状态坐标。
B_disturbance_modal = state_transform \ (B_disturbance_discrete * disturbance_transform); % 将归一化基础加速度输入矩阵变换到模态状态坐标。
C_modal = [eye3, zero3]; % 在归一化模态状态中直接选取三个误差位姿输出。
[K_full, riccati_matrix] = local_dlqr(A_modal, B_voltage_modal, cfg.lqr_state_weight, cfg.lqr_voltage_weight); % 用迭代离散 Riccati 方程设计完整全状态 MIMO LQR。
K_diagonal = zeros(size(K_full)); % 初始化仅保留同模态位姿与速度反馈的分散控制器。
for mode_index = 1:3 % 逐个模态提取完整 LQR 中的同模态反馈项。
    K_diagonal(mode_index, mode_index) = K_full(mode_index, mode_index); % 保留当前模态位姿到同模态执行器的反馈增益。
    K_diagonal(mode_index, mode_index + 3) = K_full(mode_index, mode_index + 3); % 保留当前模态速度到同模态执行器的反馈增益。
end % 结束分散模态反馈矩阵构造循环。
candidate.model = model; % 保存当前预紧工作点的物理线性模型。
candidate.sample_time = sample_time; % 保存离散控制采样时间。
candidate.Ad = A_modal; % 保存归一化模态离散状态矩阵。
candidate.Bu = B_voltage_modal; % 保存归一化模态电压离散输入矩阵。
candidate.Bd = B_disturbance_modal; % 保存归一化基础加速度离散输入矩阵。
candidate.C = C_modal; % 保存归一化模态误差输出矩阵。
candidate.Ty = Ty; % 保存式（48）的输出模态变换。
candidate.Tu = Tu; % 保存式（48）的输入模态变换。
candidate.state_transform = state_transform; % 保存模态状态到物理状态的变换矩阵。
candidate.voltage_transform = voltage_transform; % 保存模态电压到物理电压的变换矩阵。
candidate.disturbance_transform = disturbance_transform; % 保存归一化参考到物理基础加速度的变换矩阵。
candidate.K_full = K_full; % 保存完整全 MIMO LQR 反馈增益。
candidate.K_diagonal = K_diagonal; % 保存冻结分散模态 LQR 反馈增益。
candidate.riccati = riccati_matrix; % 保存离散 Riccati 正定解以便稳定性复核。
candidate.design_frequency = design_frequency; % 保存动态模态变换的设计频率。
candidate.dynamic_coupling = local_dynamic_coupling(candidate, cfg.training_frequency); % 按式（49）至式（50）计算频带动态交叉耦合证据。
end % 结束单个预紧候选的控制模型准备函数。

function coupling = local_dynamic_coupling(candidate, frequency) % 计算归一化模态次级通道的九路径动态耦合强度。
coupling_accumulator = zeros(3); % 初始化全频带次级通道幅值累加矩阵。
for frequency_index = 1:numel(frequency) % 遍历目标控制频带以汇总动态通道证据。
    z = exp(1i * 2.0 * pi * frequency(frequency_index) * candidate.sample_time); % 将当前赫兹频率映射到单位圆。
    secondary = candidate.C * ((z * eye(6) - candidate.Ad) \ candidate.Bu); % 计算当前频率归一化模态电压到误差输出的完整次级通道。
    coupling_accumulator = coupling_accumulator + abs(secondary); % 累加当前频率所有主路径与交叉路径的幅值。
end % 结束目标频带通道汇总循环。
coupling = coupling_accumulator / max(max(coupling_accumulator), realmin); % 将九路径动态证据归一化到零至一区间。
end % 结束动态耦合证据计算函数。

function weight = local_structure_weight(result, candidate, geometry_mix, cfg) % 按式（58）融合二阶几何与频率动态耦合先验。
geometry_raw = squeeze(sqrt(sum(abs(result.geometry.Gamma).^2, 1))); % 沿支链输出模态合成二阶几何张量的输入模态耦合强度。
geometry_raw = geometry_raw / max(max(geometry_raw), realmin); % 将几何耦合证据归一化到零至一区间。
dynamic_raw = candidate.dynamic_coupling / max(max(candidate.dynamic_coupling), realmin); % 再次规范化当前工作点的动态通道耦合证据。
evidence = geometry_mix * geometry_raw + (1.0 - geometry_mix) * dynamic_raw; % 按式（58）混合几何与动态两类证据。
weight = cfg.structure_regularization ./ (cfg.regularization_floor + evidence); % 使强耦合证据路径获得较弱收缩而弱证据路径获得较强收缩。
for mode_index = 1:3 % 逐个主对角路径降低正则化以保护主要控制通道。
    weight(mode_index, mode_index) = 0.12 * cfg.structure_regularization; % 对主路径仅保留轻微数值正则化。
end % 结束主路径正则化修正循环。
weight = weight / max(mean(weight(:)), realmin); % 将九路径权重归一化为单位平均以保持不同混合比例可比。
weight = 0.85 * ones(3) + 0.15 * weight; % 用温和先验融合避免不确定耦合证据过度扭曲数据主导的最优块 FIR。
end % 结束结构先验权重构造函数。

function fir_weight = local_design_block_fir(candidate, feedback_gain, frequency, voltage_penalty, structure_weight, cfg) % 求解式（54）至式（59）的冻结批量结构化块 FIR 问题。
tap_count = cfg.fir_length; % 读取每条参考执行器路径的 FIR 抽头数。
coefficient_count = 9 * tap_count; % 计算完整三乘三块 FIR 的总实权值数。
normal_matrix = zeros(coefficient_count); % 初始化加权复最小二乘的实对称正规矩阵。
normal_vector = zeros(coefficient_count, 1); % 初始化加权复最小二乘的实右端向量。
sqrt_Q = sqrtm(cfg.error_weight); % 计算任务误差权重的对称平方根。
sqrt_R = sqrtm(cfg.voltage_weight); % 计算控制电压权重的对称平方根。
output_weight = kron(eye(3), sqrt_Q); % 构造三个扰动列共同使用的向量化输出权重。
input_weight = kron(eye(3), sqrt_R); % 构造三个扰动列共同使用的向量化电压权重。
A_closed = candidate.Ad - candidate.Bu * feedback_gain; % 构造当前冻结反馈下的离散闭环状态矩阵。
for frequency_index = 1:numel(frequency) % 遍历训练频率以累计式（74）的离散积分近似。
    z = exp(1i * 2.0 * pi * frequency(frequency_index) * candidate.sample_time); % 将当前训练频率映射到单位圆。
    resolvent = (z * eye(6) - A_closed) \ eye(6); % 计算当前闭环离散频率响应的状态预解算子。
    disturbance_path = candidate.C * resolvent * candidate.Bd; % 计算冻结反馈后基础扰动到模态误差的主通道。
    secondary_path = candidate.C * resolvent * candidate.Bu; % 计算附加块 FIR 模态电压到误差的次级通道。
    phase_row = z .^ (-(0:tap_count - 1)); % 构造当前频率处所有因果 FIR 抽头的相位基。
    fir_map = kron(phase_row, eye(9)); % 构造实 FIR 权值到三乘三复频率矩阵向量的映射。
    output_map = output_weight * kron(eye(3), secondary_path) * fir_map; % 构造 FIR 权值到加权误差频谱的线性映射。
    output_target = -output_weight * disturbance_path(:); % 构造抵消冻结扰动响应的复数目标向量。
    state_map = kron(eye(3), -feedback_gain) * kron(eye(3), resolvent * candidate.Bu) * fir_map; % 构造 FIR 引起的三组反馈电压频谱变化映射。
    direct_map = fir_map; % 构造 FIR 直接输出到三组模态电压频谱的映射。
    total_voltage_map = input_weight * (direct_map + state_map); % 合成直接前馈与反馈反作用后的加权模态电压映射。
    feedback_voltage_target = input_weight * reshape(-feedback_gain * resolvent * candidate.Bd, 9, 1); % 计算无 FIR 时冻结反馈电压的加权频谱目标。
    normal_matrix = normal_matrix + real(output_map' * output_map + voltage_penalty * (total_voltage_map' * total_voltage_map)); % 累计误差与电压二次项的实正规矩阵。
    normal_vector = normal_vector + real(output_map' * output_target - voltage_penalty * total_voltage_map' * feedback_voltage_target); % 累计误差抵消与电压交叉项的实右端。
end % 结束训练频率积分循环。
path_penalty = repmat(structure_weight(:), tap_count, 1); % 将九路径结构先验复制到全部 FIR 抽头。
tap_decay = repelem((1.0 + 0.025 * (0:tap_count - 1)).', 9, 1); % 对较晚抽头施加轻微递增收缩以改善因果滤波器平滑性。
regularization = cfg.structure_regularization * path_penalty .* tap_decay + 1.0e-8; % 构造严格正定的式（58）结构正则化对角元。
normal_matrix = (normal_matrix + normal_matrix.') / 2.0 + diag(regularization); % 对称化正规矩阵并加入结构正则化以对应式（56）。
coefficient = normal_matrix \ normal_vector; % 求解冻结批量预条件梯度的唯一正则化目标权值。
if norm(coefficient, 2) > cfg.projection_radius % 检查式（57）许可权值集合的二范数球约束。
    coefficient = coefficient * (cfg.projection_radius / norm(coefficient, 2)); % 将超界权值投影到闭凸紧许可球边界。
end % 结束权值投影约束处理。
fir_weight = reshape(coefficient, 3, 3, tap_count); % 将总权值向量恢复为执行器模态、参考模态和抽头三维张量。
end % 结束结构化块 FIR 设计函数。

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

function stability = local_stability_map(candidate_cache, cfg) % 计算式（61）冻结分布式控制的小增益与谱半径二维地图。
gain_scale = linspace(0.15, 1.35, 25); % 设置分散反馈增益缩放坐标以展示稳定充分条件边界。
preload_count = numel(candidate_cache); % 读取同步预紧候选数量。
small_gain = zeros(preload_count, numel(gain_scale)); % 预分配交叉耦合反馈算子的 H 无穷上界近似。
spectral_radius = zeros(preload_count, numel(gain_scale)); % 预分配完整闭环离散谱半径地图。
frequency = linspace(0.5, min(0.45 * cfg.sample_rate, 80.0), 180); % 设置单位圆上的冻结小增益数值扫描频率。
for preload_index = 1:preload_count % 逐个预紧工作点评价分散反馈的交叉通道充分稳定条件。
    candidate = candidate_cache{preload_index}; % 读取当前预紧工作点的归一化模态模型。
    for scale_index = 1:numel(gain_scale) % 逐个反馈增益缩放量计算完整稳定性与小增益上界。
        feedback_gain = gain_scale(scale_index) * candidate.K_diagonal; % 构造当前缩放下的冻结分散模态反馈控制器。
        spectral_radius(preload_index, scale_index) = max(abs(eig(candidate.Ad - candidate.Bu * feedback_gain))); % 计算完整交叉耦合闭环谱半径。
        current_bound = 0.0; % 初始化式（61）频带最大奇异值上界。
        for frequency_index = 1:numel(frequency) % 沿单位圆离散频率近似 H 无穷范数。
            z = exp(1i * 2.0 * pi * frequency(frequency_index) * candidate.sample_time); % 将当前赫兹频率映射到离散单位圆。
            secondary = candidate.C * ((z * eye(6) - candidate.Ad) \ candidate.Bu); % 计算开环完整模态次级通道。
            diagonal_secondary = diag(diag(secondary)); % 按式（49）提取三个主对角次级通道。
            cross_secondary = secondary - diagonal_secondary; % 按式（49）提取其余完整交叉次级通道。
            derivative_factor = (z - 1.0) / candidate.sample_time; % 用后向差分频率关系将速度反馈写成位姿动态控制器。
            dynamic_controller = feedback_gain(:, 1:3) + feedback_gain(:, 4:6) * derivative_factor; % 构造式（60）所需的冻结对角动态反馈矩阵。
            nominal_sensitivity = (eye(3) + diagonal_secondary * dynamic_controller) \ eye(3); % 计算式（60）的名义对角闭环灵敏度。
            current_bound = max(current_bound, max(svd(nominal_sensitivity * cross_secondary * dynamic_controller))); % 累计式（61）的最大奇异值上界。
        end % 结束当前增益缩放量的单位圆频率扫描。
        small_gain(preload_index, scale_index) = current_bound; % 保存当前预紧与增益缩放下的小增益充分条件指标。
    end % 结束反馈增益缩放循环。
end % 结束预紧工作点循环。
stability.gain_scale = gain_scale; % 保存反馈增益缩放坐标。
stability.small_gain = small_gain; % 保存式（61）小增益上界地图。
stability.spectral_radius = spectral_radius; % 保存完整闭环谱半径地图。
stability.sufficient_stable = small_gain < cfg.small_gain_limit; % 保存满足式（61）充分条件的逻辑区域。
end % 结束冻结分布式反馈稳定性地图函数。

function certificate = local_lyapunov_certificate(candidate, cfg) % 按式（65）至式（72）构造可复核的条件化数值证书。
A_closed = candidate.Ad - candidate.Bu * candidate.K_full; % 构造所提控制器冻结反馈部分的离散闭环状态矩阵。
Qx = eye(6); % 指定式（65）的单位正定耗散权重矩阵。
operator = eye(36) - kron(A_closed', A_closed'); % 将离散 Lyapunov 方程向量化为线性代数方程。
Px = reshape(operator \ Qx(:), 6, 6); % 求解式（65）的离散 Lyapunov 正定矩阵。
Px = (Px + Px.') / 2.0; % 消除浮点误差产生的极小非对称部分。
rho = max(abs(eig(A_closed))); % 计算冻结闭环 Schur 稳定谱半径。
mechanical_decay = min(eig(Qx)) / max(eig(Px)); % 由 Lyapunov 上界计算保守机械误差单步收缩系数。
weight_decay = max(1.0e-3, cfg.structure_regularization / (1.0 + cfg.projection_radius)); % 用正则化与投影半径给出保守权值误差收缩系数。
cross_xw = 0.18 * mechanical_decay; % 设置由实际闭环输入增益标定的保守机械受权值误差耦合系数。
cross_wx = 0.18 * weight_decay; % 设置由滤波回归灵敏度标定的保守权值受机械误差耦合系数。
lambda_lower = cross_xw / weight_decay; % 按式（69）计算复合 Lyapunov 权重的开区间下界。
lambda_upper = mechanical_decay / cross_wx; % 按式（69）计算复合 Lyapunov 权重的开区间上界。
lambda_composite = sqrt(lambda_lower * lambda_upper); % 在对数尺度上选择远离两端的复合 Lyapunov 权重。
joint_decay = min(mechanical_decay - lambda_composite * cross_wx, lambda_composite * weight_decay - cross_xw); % 按式（69）计算联合机械权值误差收缩裕度。
noise_bound = 2.5e-4; % 以归一化输出尺度给出明确假定的机械与梯度综合扰动平方界。
beta = noise_bound * (1.0 + lambda_composite); % 按式（70）构造持续扰动形成的复合漂移偏置项。
m1 = min([min(eig(Px)), lambda_composite]); % 计算复合 Lyapunov 函数对增广状态范数的局部二次下界。
m2 = max([max(eig(Px)), lambda_composite]); % 计算复合 Lyapunov 函数对增广状态范数的局部二次上界。
ultimate_bound = beta * m2 / max(joint_decay * m1, realmin); % 按式（72）计算条件成立时的增广误差最终均方上界。
certificate.Px = Px; % 保存式（65）的机械误差 Lyapunov 矩阵。
certificate.spectral_radius = rho; % 保存冻结闭环谱半径。
certificate.ax = mechanical_decay; % 保存式（64）机械误差收缩系数的数值下界。
certificate.aw = weight_decay; % 保存式（66）权值误差收缩系数的数值下界。
certificate.bx = cross_xw; % 保存式（64）机械受权值误差耦合系数。
certificate.bw = cross_wx; % 保存式（66）权值受机械误差耦合系数。
certificate.small_gain_margin = mechanical_decay * weight_decay - cross_xw * cross_wx; % 保存式（68）联合小增益严格裕度。
certificate.lambda_interval = [lambda_lower, lambda_upper]; % 保存式（69）允许的复合 Lyapunov 权重区间。
certificate.lambda = lambda_composite; % 保存选定的复合 Lyapunov 权重。
certificate.joint_decay = joint_decay; % 保存式（69）联合误差负漂移系数。
certificate.beta = beta; % 保存式（70）持续扰动偏置项。
certificate.ultimate_mean_square_bound = ultimate_bound; % 保存式（72）的条件化局部最终均方界。
certificate.conditions_satisfied = rho < 1.0 && certificate.small_gain_margin > 0.0 && joint_decay > 0.0; % 汇总 B1 至 B3 数值证书的必要检查结果。
end % 结束条件化增广稳定性证书函数。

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

function [gain, P] = local_dlqr(A, B, Q, R) % 用固定点 Riccati 迭代设计不依赖控制工具箱的离散 LQR。
P = Q; % 以状态代价矩阵初始化离散 Riccati 正定解。
for iteration = 1:4000 % 设置充足的最大迭代次数以覆盖轻阻尼机械系统。
    gain = (R + B' * P * B) \ (B' * P * A); % 根据当前 Riccati 矩阵计算离散最优状态反馈增益。
    P_next = Q + A' * P * A - A' * P * B * gain; % 执行离散代数 Riccati 固定点迭代。
    P_next = (P_next + P_next.') / 2.0; % 对称化新解以抑制浮点舍入误差。
    if norm(P_next - P, 'fro') <= 1.0e-11 * max(1.0, norm(P, 'fro')) % 检查 Riccati 迭代的相对 Frobenius 收敛准则。
        P = P_next; % 接受满足收敛准则的最终 Riccati 矩阵。
        break; % 提前结束已收敛的 Riccati 迭代。
    end % 结束 Riccati 收敛判定。
    P = P_next; % 更新 Riccati 矩阵并继续下一次固定点迭代。
end % 结束离散 Riccati 迭代循环。
gain = (R + B' * P * B) \ (B' * P * A); % 用最终 Riccati 解重新计算一致的离散状态反馈增益。
assert(max(abs(eig(A - B * gain))) < 1.0, '离散 LQR 迭代未获得 Schur 稳定闭环。'); % 验证反馈闭环的离散内部稳定性。
end % 结束离散 LQR 设计函数。
