function result = preload3dof_analyze(par) % 根据文档第 2 和第 3 节公式完成几何、静力、串联机电与 MIMO 分析。
[a, b] = build_attachment_points(par); % 由平台半径、高度和周向偏置生成上下铰点。
par.geometry.a = a; % 把上平台铰点写回参数结构以供后续函数共享。
par.geometry.b = b; % 把下平台铰点写回参数结构以供后续函数共享。
[~, L_reference, J_reference] = branch_geometry(zeros(3, 1), par); % 计算参考安装位姿的支链长度与 Jacobian。
par.geometry.length_reference = L_reference; % 保存用于定义静态增量轴力的支链参考长度。
par.preload.holding_force = J_reference.' * (par.preload.transmission_ratio .* par.preload.reference); % 使外部保持力在参考预紧下与支链轴力平衡。
nominal = build_linear_model(par, par.preload.value); % 求解指定预紧下的平衡点并组装局部线性模型。
Dq = diag([par.geometry.characteristic_length, 1, 1]); % 根据式（6）构造任务坐标尺度矩阵。
J_bar = nominal.J0 * Dq / par.geometry.branch_length_scale; % 根据式（6）计算无量纲名义 Jacobian。
[U, Sigma, V] = svd(J_bar); % 根据式（8）提取几何主方向和局部几何增益。
H_bar = zeros(3, 3, 3); % 预分配三根支链的无量纲长度 Hessian。
for index = 1:3 % 逐根支链将有量纲 Hessian 转换到式（7）的无量纲坐标中。
    H_bar(:, :, index) = Dq.' * nominal.length_hessian(:, :, index) * Dq / par.geometry.branch_length_scale; % 对任务输入做双侧尺度变换并对输出长度做归一化。
end % 结束无量纲 Hessian 转换循环。
Gamma = zeros(3, 3, 3); % 预分配式（10）定义的二阶几何耦合系数张量。
singular_values = diag(Sigma); % 提取对角矩阵中的三个无量纲几何增益。
for output_mode = 1:3 % 遍历每个支链模态输出。
    for input_mode_1 = 1:3 % 遍历二次型的第一个任务模态输入。
        for input_mode_2 = 1:3 % 遍历二次型的第二个任务模态输入。
            modal_hessian = 0.0; % 初始化当前模态组合的 Hessian 投影值。
            for branch = 1:3 % 通过左奇异向量把三根支链的二阶变形合成为支链模态量。
                modal_hessian = modal_hessian + U(branch, output_mode) * (V(:, input_mode_1).' * H_bar(:, :, branch) * V(:, input_mode_2)); % 计算式（10）分子中的双线性投影。
            end % 结束左奇异向量加权循环。
            Gamma(output_mode, input_mode_1, input_mode_2) = modal_hessian / (2.0 * singular_values(output_mode)); % 按式（10）对二阶几何项进行归一化。
        end % 结束第二个输入模态循环。
    end % 结束第一个输入模态循环。
end % 结束支链模态输出循环。
[Lipschitz_J, work_radius] = estimate_local_domain(nominal.q0, J_bar, par); % 根据式（11）至式（12）估计 Jacobian 局部 Lipschitz 常数和保守工作半径。
frequency = logspace(log10(par.frequency.minimum), log10(par.frequency.maximum), par.frequency.count); % 生成用于完整 MIMO 通道的对数频率网格。
[Hb, Sb, singular_Hb, singular_Sb] = evaluate_frequency_response(nominal, par, frequency); % 按式（39）至式（41）计算主通道、次级通道及其奇异值。
preload_step = 1.0; % 使用一牛的预紧扰动执行式（42）至式（45）的中心差分校验。
Sb_sensitivity = complex(zeros(3, 3, numel(frequency), 3)); % 预分配次级通道对三个预紧参数的复数灵敏度集。
P_sensitivity = complex(zeros(3, 3, numel(frequency), 3)); % 预分配动态刚度对三个预紧参数的多路径总灵敏度。
for preload_index = 1:3 % 逐个扰动三根支链的内部预紧参数。
    preload_plus = par.preload.value; % 复制名义预紧向量用于构造正向扰动。
    preload_minus = par.preload.value; % 复制名义预紧向量用于构造负向扰动。
    preload_plus(preload_index) = preload_plus(preload_index) + preload_step; % 仅增大当前支链的预紧参数。
    preload_minus(preload_index) = preload_minus(preload_index) - preload_step; % 仅减小当前支链的预紧参数。
    model_plus = build_linear_model(par, preload_plus); % 重新求解正向扰动后的平衡位姿、几何和线性模型。
    model_minus = build_linear_model(par, preload_minus); % 重新求解负向扰动后的平衡位姿、几何和线性模型。
    [~, Sb_plus] = evaluate_frequency_response(model_plus, par, frequency); % 计算正向扰动后的完整次级通道。
    [~, Sb_minus] = evaluate_frequency_response(model_minus, par, frequency); % 计算负向扰动后的完整次级通道。
    Sb_sensitivity(:, :, :, preload_index) = (Sb_plus - Sb_minus) / (2.0 * preload_step); % 用中心差分计算式（42）的次级通道全导数。
    for frequency_index = 1:numel(frequency) % 在每个频率点组装动态刚度的全导数。
        s = 1i * 2.0 * pi * frequency(frequency_index); % 将当前频率转换为 Laplace 轴上的复频率。
        [P_plus, ~] = dynamic_stiffness(model_plus, par, s); % 计算正向扰动的任务空间动态刚度。
        [P_minus, ~] = dynamic_stiffness(model_minus, par, s); % 计算负向扰动的任务空间动态刚度。
        P_sensitivity(:, :, frequency_index, preload_index) = (P_plus - P_minus) / (2.0 * preload_step); % 用式（43）的数值等价形式计算多路径总灵敏度。
    end % 结束频率点循环。
end % 结束预紧参数灵敏度循环。
[time, state] = run_nonlinear_simulation(nominal, par); % 联立式（21）、式（28）和精确几何映射完成时域数值联调。
preload_scan = scan_preload_effects(par); % 沿同步预紧和两支链独立预紧平面扫描并量化预紧对所有关键参数的影响。
result.parameters = par; % 保存已补充铰点与参考长度的完整参数结构。
result.nominal = nominal; % 保存预紧平衡点、质量阻尼刚度与低频串联参数。
result.geometry.J_bar = J_bar; % 保存无量纲平衡点 Jacobian。
result.geometry.U = U; % 保存支链侧几何奇异向量。
result.geometry.Sigma = Sigma; % 保存三个局部几何增益。
result.geometry.V = V; % 保存任务空间几何奇异向量。
result.geometry.H_bar = H_bar; % 保存用于二阶 Taylor 映射的无量纲 Hessian。
result.geometry.Gamma = Gamma; % 保存式（10）的二阶几何耦合系数。
result.geometry.Lipschitz_J = Lipschitz_J; % 保存数值估计的局部 Jacobian Lipschitz 常数。
result.geometry.work_radius = work_radius; % 保存满足指定几何误差容限的保守无量纲工作半径。
result.frequency.value = frequency; % 保存 MIMO 频率响应所用的赫兹频率向量。
result.frequency.Hb = Hb; % 保存基座广义位移到相对任务位移的完整主通道。
result.frequency.Sb = Sb; % 保存三路物理压电电压到三个任务输出的完整次级通道。
result.frequency.singular_Hb = singular_Hb; % 保存主通道在每个频率点的三个奇异值。
result.frequency.singular_Sb = singular_Sb; % 保存次级通道在每个频率点的三个奇异值。
result.sensitivity.Sb = Sb_sensitivity; % 保存完整次级通道对三个预紧参数的复数全导数。
result.sensitivity.P = P_sensitivity; % 保存动态刚度对三个预紧参数的复数全导数。
result.simulation.time = time; % 保存非线性联调仿真的时间向量。
result.simulation.state = state; % 保存任务位姿、速度、金属橡胶变形和迟滞内力状态。
result.preload_scan = preload_scan; % 保存同步预紧、非对称预紧平面和预紧频响瀑布所需的数值结果。
result.validation = validate_result(result); % 执行平衡残差、频率范围、正定性和数值有限性检查。
end % 结束主分析函数。

function scan = scan_preload_effects(par) % 使用原有静平衡与线性化逻辑系统扫描预紧对几何、刚度、主动增益、模态与耦合的影响。
common_preload = linspace(par.preload.scan_common_minimum, par.preload.scan_common_maximum, par.preload.scan_common_count); % 生成三根支链同步变化的内部预紧扫描向量。
waterfall_frequency = logspace(log10(1.0), log10(40.0), 220); % 生成聚焦一阶模态及隔振过渡段的预紧频响瀑布频率网格。
common_count = numel(common_preload); % 读取同步预紧扫描工况的数量。
natural_frequency = zeros(common_count, 3); % 预分配各个同步预紧工况下的三个固有频率。
k_eq = zeros(common_count, 3); % 预分配各个同步预紧工况下的三根支链串联等效刚度。
b_eq = zeros(common_count, 3); % 预分配各个同步预紧工况下的三根支链有效电压力增益。
q0 = zeros(common_count, 3); % 预分配各个同步预紧工况下的静态平衡位姿。
f0 = zeros(common_count, 3); % 预分配各个同步预紧工况下的平台端静态支链轴力。
Kgeo_norm = zeros(common_count, 1); % 预分配初应力几何刚度谱范数随同步预紧的变化。
coupling_index = zeros(common_count, 1); % 预分配任务空间刚度非对角能量与对角能量的比值。
condition_number = zeros(common_count, 1); % 预分配各预紧工况下低频任务空间刚度的条件数。
waterfall_gain_db = zeros(common_count, numel(waterfall_frequency)); % 预分配不同预紧下基座主通道最大奇异值的分贝瀑布数据。
mass_matrix = zeros(3, 3, common_count); % 预分配协同控制设计所需的任务空间质量矩阵族。
damping_matrix = zeros(3, 3, common_count); % 预分配协同控制设计所需的任务空间阻尼矩阵族。
stiffness_matrix = zeros(3, 3, common_count); % 预分配协同控制设计所需的任务空间刚度矩阵族。
actuator_force_matrix = zeros(3, 3, common_count); % 预分配物理电压到任务广义力的低频有效输入矩阵族。
jacobian_matrix = zeros(3, 3, common_count); % 预分配各同步预紧工作点的精确平衡 Jacobian 矩阵族。
for preload_index = 1:common_count % 逐个同步预紧工况重用原有平衡求解与局部线性化流程。
    current_preload = common_preload(preload_index) * ones(3, 1); % 将当前标量同步预紧复制到三根支链。
    current_model = build_linear_model(par, current_preload); % 在当前预紧下重新求静平衡并构造完整局部线性模型。
    natural_frequency(preload_index, :) = current_model.natural_frequency(:).'; % 保存当前预紧工况的三个排序固有频率。
    k_eq(preload_index, :) = current_model.k_eq(:).'; % 保存当前预紧工况的三个串联等效刚度。
    b_eq(preload_index, :) = current_model.b_eq(:).'; % 保存当前预紧工况的三个有效电压力增益。
    q0(preload_index, :) = current_model.q0(:).'; % 保存当前预紧工况的静态平衡位姿。
    f0(preload_index, :) = current_model.f0(:).'; % 保存当前预紧工况的平台端静态支链轴力。
    Kgeo_norm(preload_index) = norm(current_model.Kgeo, 2); % 用谱范数量化当前预紧产生的几何刚度总强度。
    diagonal_stiffness = diag(diag(current_model.K)); % 提取当前任务空间刚度矩阵的纯对角部分。
    coupling_index(preload_index) = norm(current_model.K - diagonal_stiffness, 'fro') / norm(diagonal_stiffness, 'fro'); % 用 Frobenius 范数比值量化非对角局部动力学耦合。
    condition_number(preload_index) = cond(current_model.K); % 计算当前预紧下任务空间刚度的数值条件数。
    [~, ~, singular_Hb] = evaluate_frequency_response(current_model, par, waterfall_frequency); % 计算当前预紧工况的基座主通道奇异值频响。
    waterfall_gain_db(preload_index, :) = 20.0 * log10(max(singular_Hb(1, :), realmin)); % 将最大奇异值转换为分贝以形成预紧频响瀑布。
    mass_matrix(:, :, preload_index) = current_model.M; % 保存当前预紧工作点的完整质量矩阵以供第四部分复用。
    damping_matrix(:, :, preload_index) = current_model.C; % 保存当前预紧工作点的完整阻尼矩阵以供第四部分复用。
    stiffness_matrix(:, :, preload_index) = current_model.K; % 保存当前预紧工作点的完整刚度矩阵以供第四部分复用。
    actuator_force_matrix(:, :, preload_index) = current_model.J0.' * diag(current_model.b_eq); % 保存当前预紧工作点物理电压到任务广义力的映射矩阵。
    jacobian_matrix(:, :, preload_index) = current_model.J0; % 保存当前预紧工作点的精确支链速度 Jacobian。
end % 结束同步预紧扫描循环。
plane_preload = linspace(par.preload.scan_plane_minimum, par.preload.scan_plane_maximum, par.preload.scan_plane_count); % 生成第一与第二支链独立预紧的平面坐标向量。
[P1, P2] = meshgrid(plane_preload, plane_preload); % 构造两支链独立预紧组合的二维网格。
plane_frequency_1 = zeros(size(P1)); % 预分配预紧平面上的第一固有频率响应面。
plane_frequency_3 = zeros(size(P1)); % 预分配预紧平面上的第三固有频率响应面。
plane_coupling = zeros(size(P1)); % 预分配预紧平面上的任务空间刚度耦合指标。
plane_tilt = zeros(size(P1)); % 预分配预紧平面上的静平衡转角合量。
for row = 1:size(P1, 1) % 遍历第二支链预紧坐标所对应的网格行。
    for column = 1:size(P1, 2) % 遍历第一支链预紧坐标所对应的网格列。
        current_preload = [P1(row, column); P2(row, column); par.preload.value(3)]; % 保持第三支链预紧不变并构造当前非对称预紧组合。
        current_model = build_linear_model(par, current_preload); % 对当前非对称预紧组合重新求解静平衡和局部动力学。
        plane_frequency_1(row, column) = current_model.natural_frequency(1); % 保存当前预紧组合的最低固有频率。
        plane_frequency_3(row, column) = current_model.natural_frequency(3); % 保存当前预紧组合的最高固有频率。
        diagonal_stiffness = diag(diag(current_model.K)); % 提取当前非对称预紧组合的刚度对角部分。
        plane_coupling(row, column) = norm(current_model.K - diagonal_stiffness, 'fro') / norm(diagonal_stiffness, 'fro'); % 保存当前预紧组合的非对角刚度耦合比值。
        plane_tilt(row, column) = 1.0e3 * hypot(current_model.q0(2), current_model.q0(3)); % 以毫弧度为单位保存当前静平衡转角合量。
    end % 结束第一支链预紧坐标循环。
end % 结束第二支链预紧坐标循环。
scan.common_preload = common_preload; % 保存同步预紧扫描的横坐标向量。
scan.natural_frequency = natural_frequency; % 保存三个固有频率随同步预紧的变化。
scan.k_eq = k_eq; % 保存三根支链串联等效刚度随同步预紧的变化。
scan.b_eq = b_eq; % 保存三根支链有效电压力增益随同步预紧的变化。
scan.q0 = q0; % 保存静态平衡位姿随同步预紧的变化。
scan.f0 = f0; % 保存平台端静态轴力随同步预紧的变化。
scan.Kgeo_norm = Kgeo_norm; % 保存初应力几何刚度强度随同步预紧的变化。
scan.coupling_index = coupling_index; % 保存任务空间刚度耦合指标随同步预紧的变化。
scan.condition_number = condition_number; % 保存任务空间刚度条件数随同步预紧的变化。
scan.waterfall_frequency = waterfall_frequency; % 保存预紧频响瀑布的赫兹频率坐标。
scan.waterfall_gain_db = waterfall_gain_db; % 保存主通道最大奇异值随预紧和频率变化的分贝曲面。
scan.M = mass_matrix; % 保存同步预紧扫描对应的完整质量矩阵族。
scan.C = damping_matrix; % 保存同步预紧扫描对应的完整阻尼矩阵族。
scan.K = stiffness_matrix; % 保存同步预紧扫描对应的完整刚度矩阵族。
scan.Bu = actuator_force_matrix; % 保存同步预紧扫描对应的物理电压广义力输入矩阵族。
scan.J0 = jacobian_matrix; % 保存同步预紧扫描对应的平衡 Jacobian 矩阵族。
scan.P1 = P1; % 保存第一支链预紧平面网格。
scan.P2 = P2; % 保存第二支链预紧平面网格。
scan.plane_frequency_1 = plane_frequency_1; % 保存最低固有频率对两支链非对称预紧的响应面。
scan.plane_frequency_3 = plane_frequency_3; % 保存最高固有频率对两支链非对称预紧的响应面。
scan.plane_coupling = plane_coupling; % 保存任务空间刚度耦合对两支链非对称预紧的响应面。
scan.plane_tilt = plane_tilt; % 保存静平衡倾斜对两支链非对称预紧的响应面。
end % 结束预紧影响系统扫描函数。

function [a, b] = build_attachment_points(par) % 根据半径、方位角、高度和扭角生成三维铰点。
a = zeros(3, 3); % 预分配上平台动坐标系中的三个铰点向量。
b = zeros(3, 3); % 预分配下平台固定坐标系中的三个铰点向量。
for branch = 1:3 % 逐根支链计算上下铰点坐标。
    lower_angle = par.geometry.azimuth(branch); % 读取当前下铰点的方位角。
    upper_angle = lower_angle + par.geometry.top_twist(branch); % 在下铰点方位上叠加小幅上平台扭角。
    b(:, branch) = [par.geometry.base_radius(branch) * cos(lower_angle); par.geometry.base_radius(branch) * sin(lower_angle); 0.0]; % 生成下平台铰点的三维位置。
    a(:, branch) = [par.geometry.top_radius(branch) * cos(upper_angle); par.geometry.top_radius(branch) * sin(upper_angle); par.geometry.height(branch)]; % 生成带高度的上平台铰点位置。
end % 结束铰点构造循环。
end % 结束铰点构造函数。

function model = build_linear_model(par, preload) % 求解给定预紧下的静平衡并构造局部线性模型。
[q0, f0, residual_norm, tangent_static] = solve_static_equilibrium(par, preload); % 根据式（15）和式（16）计算静平衡工作点。
[line_vectors, L0, J0] = branch_geometry(q0, par); % 在预紧平衡点计算精确支链几何与 Jacobian。
length_hessian = branch_length_hessian(q0, par); % 对每根支链长度做二阶中心差分以获得式（38）所需 Hessian。
Kgeo = zeros(3, 3); % 初始化由静态支链轴力产生的初应力几何刚度。
for branch = 1:3 % 按式（38）累加三根支链的初应力几何刚度。
    Kgeo = Kgeo + f0(branch) * length_hessian(:, :, branch); % 将当前支链长度 Hessian 按其静态轴力加权。
end % 结束几何刚度累加循环。
k1 = par.material.k1_reference + par.material.k1_preload_slope .* (preload - par.preload.reference); % 以线性局部关系表示金属橡胶刚度随预紧的变化。
k_m_tangent = k1 + par.material.hysteresis_A; % 将 Bouc-Wen 零状态切线增益加入金属橡胶小信号刚度。
c_m_tangent = par.material.c1 + par.material.c2; % 在速率幂为一时合并金属橡胶的两个黏性耗散系数。
k_p = par.piezo.stiffness; % 为低频串联凝聚引用压电堆机械刚度。
c_p = par.piezo.damping; % 为低频串联凝聚引用压电堆机械阻尼。
k_eq = (k_m_tangent .* k_p) ./ (k_m_tangent + k_p); % 根据式（34）计算三根支链的低频串联等效刚度。
c_eq = (c_m_tangent .* k_p.^2 + c_p .* k_m_tangent.^2) ./ (k_m_tangent + k_p).^2; % 对式（32）在零频处求导得到串联等效阻尼。
b_eq = (k_m_tangent ./ (k_m_tangent + k_p)) .* par.piezo.blocked_force_gain; % 根据式（34）计算低频有效电压到支链力增益。
mass_mapping = [1.0, par.rigid_body.com_offset(2), -par.rigid_body.com_offset(1)]; % 将质心法向速度表示为三个任务广义速度的线性组合。
M = par.rigid_body.mass * (mass_mapping.' * mass_mapping) + diag([0.0, par.rigid_body.inertia_x, par.rigid_body.inertia_y]); % 由质心平动和两轴转动动能构造对称正定质量矩阵。
K = par.background.stiffness + Kgeo + J0.' * diag(k_eq) * J0; % 根据式（39）组装零频任务空间刚度矩阵。
C = par.background.damping + J0.' * diag(c_eq) * J0; % 将三根串联支链的等效阻尼投影到完整任务空间。
[mode_shape, eigenvalue_matrix] = eig((K + K.') / 2.0, (M + M.') / 2.0); % 求解对称化广义特征值问题以获取三个固有模态。
natural_frequency = sqrt(max(real(diag(eigenvalue_matrix)), 0.0)) / (2.0 * pi); % 将广义特征值转换为赫兹单位的固有频率。
[natural_frequency, order] = sort(natural_frequency); % 将三个固有频率按从低到高排列。
mode_shape = mode_shape(:, order); % 按频率排序同步重排模态向量。
model.preload = preload; % 保存构造当前工作点所用的三个预紧参数。
model.q0 = q0; % 保存由安装边界和预紧共同决定的静态平衡位姿。
model.f0 = f0; % 保存静平衡时实际传递至平台的三根支链轴力。
model.static_residual_norm = residual_norm; % 保存式（15）静力平衡残差的二范数。
model.static_tangent = tangent_static; % 保存式（16）中的静力残差切线刚度。
model.line_vectors = line_vectors; % 保存平衡点三根支链的端点连线向量。
model.L0 = L0; % 保存平衡点三根支链的精确轴向长度。
model.J0 = J0; % 保存平衡点的精确任务速度到支链速度 Jacobian。
model.length_hessian = length_hessian; % 保存三根支链长度函数在平衡点的 Hessian。
model.Kgeo = (Kgeo + Kgeo.') / 2.0; % 对数值差分得到的初应力几何刚度做对称化。
model.k1 = k1; % 保存当前预紧点的金属橡胶基本线性刚度。
model.k_m_tangent = k_m_tangent; % 保存包含迟滞初始增益的金属橡胶总切线刚度。
model.c_m_tangent = c_m_tangent; % 保存金属橡胶小信号等效黏性阻尼。
model.k_eq = k_eq; % 保存式（34）的低频串联等效刚度。
model.c_eq = c_eq; % 保存串联动态刚度在零频处的等效阻尼系数。
model.b_eq = b_eq; % 保存式（34）的低频有效电压力增益。
model.M = (M + M.') / 2.0; % 保存对称化任务空间质量矩阵。
model.C = (C + C.') / 2.0; % 保存对称化任务空间低频阻尼矩阵。
model.K = (K + K.') / 2.0; % 保存对称化任务空间低频刚度矩阵。
model.mode_shape = mode_shape; % 保存按固有频率排序后的三个任务空间模态向量。
model.natural_frequency = natural_frequency; % 保存三个主要方向的无阻尼固有频率。
end % 结束局部线性模型构造函数。

function [q0, f0, residual_norm, tangent] = solve_static_equilibrium(par, preload) % 用带回溯的 Newton 法求解式（15）静力平衡。
q0 = zeros(3, 1); % 从参考安装位姿开始搜索当前预紧的平衡点。
for iteration = 1:40 % 限制 Newton 迭代次数以便在装配参数异常时及时报错。
    residual = static_residual(q0, par, preload); % 计算当前位姿的广义静力平衡残差。
    tangent = numerical_jacobian(@(q) static_residual(q, par, preload), q0, par.geometry.fd_step); % 计算式（16）中的静力切线刚度。
    if norm(residual, 2) < 1.0e-10 % 在广义力残差达到严格容限时提前结束迭代。
        break; % 跳出已经收敛的 Newton 循环。
    end % 结束收敛判定。
    step = -tangent \ residual; % 解线性化静平衡方程得到 Newton 位姿修正量。
    scale = 1.0; % 初始化回溯线搜索的完整步长系数。
    while norm(static_residual(q0 + scale * step, par, preload), 2) > norm(residual, 2) && scale > 1.0 / 128.0 % 当残差未降低时逐次折半 Newton 步长。
        scale = 0.5 * scale; % 折半位姿更新步长以增强非线性平衡求解的稳健性。
    end % 结束回溯线搜索循环。
    q0 = q0 + scale * step; % 用通过残差检查的步长更新静态平衡位姿。
end % 结束 Newton 静平衡迭代。
[~, lengths] = branch_geometry(q0, par); % 计算已收敛平衡位姿下的三根支链长度。
f0 = par.preload.transmission_ratio .* preload + par.preload.static_branch_stiffness .* (lengths - par.geometry.length_reference); % 区分元件内部预紧与平台端实际传力并计算后者。
residual_norm = norm(static_residual(q0, par, preload), 2); % 计算最终平衡点处式（15）残差的二范数。
tangent = numerical_jacobian(@(q) static_residual(q, par, preload), q0, par.geometry.fd_step); % 在最终平衡点重新计算式（16）切线刚度。
end % 结束静平衡求解函数。

function residual = static_residual(q, par, preload) % 按式（15）计算静态广义力平衡残差。
[~, lengths, J] = branch_geometry(q, par); % 在当前位姿计算支链长度与对偶力映射 Jacobian。
f0 = par.preload.transmission_ratio .* preload + par.preload.static_branch_stiffness .* (lengths - par.geometry.length_reference); % 计算当前位姿下传递至平台的静态支链轴力。
residual = J.' * f0 - par.preload.holding_force; % 将支链广义恢复力与安装保持反力之差定义为静力残差。
end % 结束静力残差函数。

function [line_vectors, lengths, J] = branch_geometry(q, par) % 按式（1）至式（4）计算精确几何与 Jacobian。
z = q(1); % 读取平台法向相对平动量。
theta_x = q(2); % 读取平台先后旋转序列中的 x 轴转角。
theta_y = q(3); % 读取平台先后旋转序列中的 y 轴转角。
Rx = [1, 0, 0; 0, cos(theta_x), -sin(theta_x); 0, sin(theta_x), cos(theta_x)]; % 构造绕 x 轴的基本旋转矩阵。
Ry = [cos(theta_y), 0, sin(theta_y); 0, 1, 0; -sin(theta_y), 0, cos(theta_y)]; % 构造绕 y 轴的基本旋转矩阵。
dRx = [0, 0, 0; 0, -sin(theta_x), -cos(theta_x); 0, cos(theta_x), -sin(theta_x)]; % 计算 x 轴旋转矩阵对 x 转角的解析导数。
dRy = [-sin(theta_y), 0, cos(theta_y); 0, 0, 0; -cos(theta_y), 0, -sin(theta_y)]; % 计算 y 轴旋转矩阵对 y 转角的解析导数。
R = Rx * Ry; % 按文档约定的先 y 后 x 旋转顺序组合相对姿态矩阵。
r = [0.0; 0.0; z]; % 构造只含法向平动的平台相对位移向量。
line_vectors = zeros(3, 3); % 预分配式（2）中三根支链的端点连线向量。
lengths = zeros(3, 1); % 预分配三根支链的欧氏长度。
J = zeros(3, 3); % 预分配式（4）中的三乘三几何 Jacobian。
for branch = 1:3 % 逐根支链执行精确端点几何和长度微分。
    line_vectors(:, branch) = r + R * par.geometry.a(:, branch) - par.geometry.b(:, branch); % 根据式（2）计算当前支链端点连线向量。
    lengths(branch) = norm(line_vectors(:, branch), 2); % 使用欧氏范数计算当前支链轴向长度。
    direction = line_vectors(:, branch) / lengths(branch); % 根据式（2）得到当前支链的单位方向向量。
    J(branch, 1) = direction.' * [0.0; 0.0; 1.0]; % 计算支链长度对法向平动的一阶导数。
    J(branch, 2) = direction.' * (dRx * Ry * par.geometry.a(:, branch)); % 计算支链长度对 x 轴转角的一阶导数。
    J(branch, 3) = direction.' * (Rx * dRy * par.geometry.a(:, branch)); % 计算支链长度对 y 轴转角的一阶导数。
end % 结束支链几何计算循环。
end % 结束精确支链几何函数。

function Hessian = branch_length_hessian(q, par) % 用对称中心差分计算三个长度函数的 Hessian。
Hessian = zeros(3, 3, 3); % 预分配三个三乘三支链长度 Hessian。
step = par.geometry.fd_step; % 读取针对平动和转角分别设置的数值微分步长。
[~, center_length] = branch_geometry(q, par); % 计算 Hessian 展开点的三根支链长度。
for first = 1:3 % 遍历 Hessian 的第一个任务坐标索引。
    direction_first = zeros(3, 1); % 初始化第一个中心差分方向向量。
    direction_first(first) = step(first); % 在当前任务坐标方向上施加对应差分步长。
    [~, plus_length] = branch_geometry(q + direction_first, par); % 计算当前坐标正向扰动后的支链长度。
    [~, minus_length] = branch_geometry(q - direction_first, par); % 计算当前坐标负向扰动后的支链长度。
    for branch = 1:3 % 逐根支链写入 Hessian 对角元素。
        Hessian(first, first, branch) = (plus_length(branch) - 2.0 * center_length(branch) + minus_length(branch)) / step(first)^2; % 使用三点中心差分计算纯二阶偏导数。
    end % 结束 Hessian 对角元素的支链循环。
    for second = first + 1:3 % 仅计算 Hessian 上三角中的混合二阶偏导数。
        direction_second = zeros(3, 1); % 初始化第二个中心差分方向向量。
        direction_second(second) = step(second); % 在第二个任务坐标方向上施加对应差分步长。
        [~, length_pp] = branch_geometry(q + direction_first + direction_second, par); % 计算两个坐标均正向扰动的支链长度。
        [~, length_pm] = branch_geometry(q + direction_first - direction_second, par); % 计算第一坐标正向且第二坐标负向扰动的长度。
        [~, length_mp] = branch_geometry(q - direction_first + direction_second, par); % 计算第一坐标负向且第二坐标正向扰动的长度。
        [~, length_mm] = branch_geometry(q - direction_first - direction_second, par); % 计算两个坐标均负向扰动的支链长度。
        for branch = 1:3 % 逐根支链写入 Hessian 混合元素及其对称位置。
            mixed_value = (length_pp(branch) - length_pm(branch) - length_mp(branch) + length_mm(branch)) / (4.0 * step(first) * step(second)); % 用四点中心差分计算混合二阶偏导数。
            Hessian(first, second, branch) = mixed_value; % 将混合二阶偏导数写入 Hessian 上三角。
            Hessian(second, first, branch) = mixed_value; % 利用光滑长度函数的混合偏导对称性填充下三角。
        end % 结束 Hessian 混合元素的支链循环。
    end % 结束第二个任务坐标循环。
end % 结束第一个任务坐标循环。
end % 结束支链长度 Hessian 函数。

function Jacobian = numerical_jacobian(fun, point, step) % 对向量函数使用逐坐标中心差分计算 Jacobian。
center_value = fun(point); % 计算中心点函数值以确定输出维度。
Jacobian = zeros(numel(center_value), numel(point)); % 按输出与输入维度预分配数值 Jacobian。
for index = 1:numel(point) % 逐个输入坐标执行对称中心差分。
    direction = zeros(size(point)); % 初始化当前输入坐标的差分方向。
    direction(index) = step(index); % 在当前坐标方向设置具有合适量纲的差分步长。
    Jacobian(:, index) = (fun(point + direction) - fun(point - direction)) / (2.0 * step(index)); % 使用两点中心差分计算当前 Jacobian 列。
end % 结束数值 Jacobian 列循环。
end % 结束数值 Jacobian 函数。

function [Lipschitz_J, work_radius] = estimate_local_domain(q0, J_bar_0, par) % 数值估计式（11）的 Jacobian Lipschitz 常数和式（12）工作半径。
rng(7, 'twister'); % 固定随机数种子以使局部方向抽样可以完全复现。
Dq = diag([par.geometry.characteristic_length, 1, 1]); % 构造有量纲任务坐标到无量纲坐标的尺度矩阵。
sample_radius = 0.04; % 在四百分之一无量纲半径内估计局部 Jacobian 变化率。
Lipschitz_J = 0.0; % 初始化采样得到的 Jacobian Lipschitz 常数上界。
for sample = 1:240 % 使用多个球面方向及随机半径搜索最大局部变化率。
    direction = randn(3, 1); % 生成一个三维高斯随机方向。
    direction = direction / norm(direction, 2); % 将随机方向归一化到单位球面。
    radius = sample_radius * (0.15 + 0.85 * rand()); % 避免过小半径并均匀覆盖局部工作球。
    q_bar = radius * direction; % 构造当前样本的无量纲任务位姿增量。
    [~, ~, J] = branch_geometry(q0 + Dq * q_bar, par); % 将无量纲样本变换为有量纲位姿后计算精确 Jacobian。
    J_bar = J * Dq / par.geometry.branch_length_scale; % 把样本位姿处的 Jacobian 转换为无量纲形式。
    local_rate = norm(J_bar - J_bar_0, 2) / norm(q_bar, 2); % 计算当前方向上 Jacobian 变化的谱范数比率。
    Lipschitz_J = max(Lipschitz_J, local_rate); % 保留所有样本中的最大局部变化率。
end % 结束 Jacobian Lipschitz 常数抽样循环。
minimum_singular_value = min(svd(J_bar_0)); % 计算式（11）分母中的名义最小奇异值。
work_radius = 2.0 * par.geometry.error_tolerance * minimum_singular_value / max(Lipschitz_J, eps); % 按式（12）计算保证指定截断误差的保守工作半径。
end % 结束局部工作域估计函数。

function [P, Gu] = dynamic_stiffness(model, par, s) % 按式（32）、式（33）和式（39）计算频率相关串联与任务空间动态刚度。
Z_m = model.k_m_tangent + model.c_m_tangent * s; % 使用力与位移之比定义金属橡胶的小信号动态刚度。
Z_p = par.piezo.stiffness + par.piezo.damping * s; % 根据式（31）计算压电机械端的有限动态刚度。
Z_eq_vector = (Z_m .* Z_p) ./ (Z_m + Z_p); % 根据式（32）用动态柔度之和的倒数凝聚两个串联元件。
G_u_vector = (Z_m ./ (Z_m + Z_p)) .* par.piezo.blocked_force_gain; % 根据式（33）计算频率相关的有效电压到支链力增益。
Z_eq = diag(Z_eq_vector); % 将三根轴向支链的串联动态刚度组装为对角矩阵。
Gu = diag(G_u_vector); % 将三根物理压电支链的有效电压力增益组装为对角矩阵。
P = s^2 * model.M + s * par.background.damping + par.background.stiffness + model.Kgeo + model.J0.' * Z_eq * model.J0; % 按式（39）组装包含非对角耦合的完整任务空间动态刚度。
end % 结束频率相关动态刚度函数。

function [Hb, Sb, singular_Hb, singular_Sb] = evaluate_frequency_response(model, par, frequency) % 按式（40）和式（41）计算完整三乘三主通道与次级通道。
point_count = numel(frequency); % 读取频率网格中的总采样点数。
Hb = complex(zeros(3, 3, point_count)); % 预分配基座广义位移到任务相对位移的完整主通道。
Sb = complex(zeros(3, 3, point_count)); % 预分配物理压电电压到任务位移的完整次级通道。
singular_Hb = zeros(3, point_count); % 预分配主通道在每个频率点的三个奇异值。
singular_Sb = zeros(3, point_count); % 预分配次级通道在每个频率点的三个奇异值。
C_y = eye(3); % 使用直接测量三个任务位姿的单位输出选择算子。
for index = 1:point_count % 逐个频率点解三乘三复动态刚度方程。
    s = 1i * 2.0 * pi * frequency(index); % 将赫兹频率转换为 Laplace 轴上的复频率。
    [P, Gu] = dynamic_stiffness(model, par, s); % 计算当前频率的完整动态刚度和有效压电增益。
    B_b = -model.M * s^2; % 把基座广义位移按相对坐标动力学转换为广义惯性激励。
    Hb(:, :, index) = C_y * (P \ B_b); % 按式（41）计算当前频率的完整基座主通道。
    Sb(:, :, index) = C_y * (P \ (model.J0.' * Gu)); % 按式（41）计算当前频率的完整物理电压次级通道。
    singular_Hb(:, index) = svd(Hb(:, :, index)); % 保存当前频率主通道的最坏方向与其他两个奇异增益。
    singular_Sb(:, index) = svd(Sb(:, :, index)); % 保存当前频率次级通道的三个奇异增益。
end % 结束 MIMO 频率响应循环。
end % 结束 MIMO 频率响应函数。

function [time, state] = run_nonlinear_simulation(model, par) % 联立精确几何、串联内状态和 Bouc-Wen 迟滞执行时域联调。
time = (0.0:1.0 / par.simulation.sample_rate:par.simulation.duration).'; % 生成固定输出采样时刻以便比较三个任务方向的响应。
initial_state = zeros(12, 1); % 以预紧平衡点、零速度、零增量变形和零迟滞内力作为初值。
options = odeset('RelTol', par.simulation.relative_tolerance, 'AbsTol', par.simulation.absolute_tolerance, 'MaxStep', 1.0 / 5000.0); % 设置严格误差容限和最大积分步长以捕捉迟滞与串联内状态。
[time, state] = ode45(@(t, x) nonlinear_rhs(t, x, model, par), time, initial_state, options); % 使用自适应 Runge-Kutta 方法求解十二维非线性状态方程。
end % 结束非线性时域仿真函数。

function derivative = nonlinear_rhs(time, state, model, par) % 定义与式（21）、式（28）和式（37）一致的非线性状态方程。
q = state(1:3); % 从状态向量读取相对预紧平衡点的三个任务位姿。
velocity = state(4:6); % 从状态向量读取三个任务广义速度。
x_m = state(7:9); % 从状态向量读取三个金属橡胶元件的增量变形。
h = state(10:12); % 从状态向量读取三个 Bouc-Wen 迟滞内力。
[~, lengths, J] = branch_geometry(model.q0 + q, par); % 在当前绝对局部位姿计算精确支链长度与 Jacobian。
delta = lengths - model.L0; % 根据式（3）计算相对预紧平衡长度的支链总变形。
delta_velocity = J * velocity; % 根据式（4）把任务广义速度映射为三根支链轴向速度。
omega = 2.0 * pi * par.simulation.base_frequency; % 将联调激励频率从赫兹转换为弧度每秒。
phase = [0.0; 0.7; 1.3]; % 设置三个物理压电通道不同的相位以激发完整 MIMO 响应。
voltage = par.simulation.voltage_amplitude .* sin(omega * time + phase); % 生成用于验证有效电压力映射的小幅三通道开环电压。
elastic_force = model.k1 .* x_m + par.material.k2 .* x_m .* abs(x_m) + par.material.k3 .* x_m.^3; % 根据式（19）计算金属橡胶非线性弹性增量力。
velocity_denominator = par.material.c1 + par.material.c2 + par.piezo.damping; % 在速率幂为一时提取式（28）中内部速度的正单调系数。
x_m_velocity = (par.piezo.stiffness .* delta + par.piezo.damping .* delta_velocity - par.piezo.blocked_force_gain .* voltage - elastic_force - h - par.piezo.stiffness .* x_m) ./ velocity_denominator; % 由式（28）显式求解金属橡胶内部变形速度。
viscous_force = (par.material.c1 + par.material.c2) .* x_m_velocity; % 根据式（20）在速率幂为一时计算金属橡胶耗散力。
dynamic_branch_force = elastic_force + viscous_force + h; % 根据式（18）合成三根支链偏离平衡轴力的动态增量力。
h_velocity = par.material.hysteresis_A .* x_m_velocity - par.material.hysteresis_beta .* abs(x_m_velocity) .* abs(h).^(par.material.hysteresis_n - 1.0) .* h - par.material.hysteresis_gamma .* x_m_velocity .* abs(h).^par.material.hysteresis_n; % 根据式（21）计算 Bouc-Wen 迟滞内力演化率。
base_phase = [0.0; 0.45; 1.05]; % 设置三个基座广义加速度的不同相位以产生同步多轴工况。
base_acceleration = par.simulation.base_acceleration .* sin(omega * time + base_phase); % 生成位于一阶模态附近的多轴基座加速度输入。
base_force = -model.M * base_acceleration; % 按相对坐标动力学将基座广义加速度转换为广义惯性力。
support_increment = J.' * (model.f0 + dynamic_branch_force) - model.J0.' * model.f0; % 用精确力映射保留静轴力乘 Jacobian 变化产生的几何刚度效应。
acceleration = model.M \ (base_force - par.background.damping * velocity - par.background.stiffness * q - support_increment); % 根据式（37）求解三个任务方向的广义加速度。
derivative = [velocity; acceleration; x_m_velocity; h_velocity]; % 按位姿、速度、内部变形和迟滞内力顺序组装十二维状态导数。
end % 结束非线性状态方程函数。

function validation = validate_result(result) % 对平衡、模态、正定性、通道和时域状态执行自动数值检查。
frequency_ok = all(isfinite(result.nominal.natural_frequency)) && all(result.nominal.natural_frequency > 0.0) && issorted(result.nominal.natural_frequency); % 检查整体广义特征值问题得到的固有频率是否有限、为正并按升序排列。
mass_positive = min(eig(result.nominal.M)) > 0.0; % 检查任务空间质量矩阵是否严格正定。
stiffness_positive = min(eig(result.nominal.K)) > 0.0; % 检查包含支链与几何刚度的局部总刚度是否严格正定。
static_ok = result.nominal.static_residual_norm < 1.0e-7; % 检查式（15）的静力平衡残差是否达到数值精度要求。
frequency_response_finite = all(isfinite(result.frequency.Hb(:))) && all(isfinite(result.frequency.Sb(:))); % 检查所有主次级通道频率点是否均为有限复数。
simulation_finite = all(isfinite(result.simulation.state(:))); % 检查非线性时域联调的全部状态是否保持有限。
assert(frequency_ok, '整体质量刚度模型求得的固有频率无效。'); % 在广义特征值求解得到非有限值、非正值或排序异常时立即停止并报错。
assert(mass_positive, '任务空间质量矩阵不正定。'); % 在质量矩阵丢失正定性时立即停止并报错。
assert(stiffness_positive, '平衡点局部刚度矩阵不正定。'); % 在局部刚度丢失正定性时立即停止并报错。
assert(static_ok, '静力平衡残差超出容限。'); % 在预紧平衡点未充分收敛时立即停止并报错。
assert(frequency_response_finite, 'MIMO 频率响应中存在非有限数值。'); % 在动态刚度求逆或通道计算产生非有限值时报错。
assert(simulation_finite, '非线性时域仿真发散或产生非有限状态。'); % 在非线性联调仿真产生发散状态时立即停止并报错。
validation.frequency_solution_valid = frequency_ok; % 记录整体质量刚度系统固有频率解的有限性、正值性和排序检查结果。
validation.mass_positive_definite = mass_positive; % 记录质量矩阵正定性检查结果。
validation.stiffness_positive_definite = stiffness_positive; % 记录局部刚度矩阵正定性检查结果。
validation.static_equilibrium = static_ok; % 记录预紧平衡残差检查结果。
validation.frequency_response_finite = frequency_response_finite; % 记录完整 MIMO 频率响应的有限性检查结果。
validation.simulation_finite = simulation_finite; % 记录非线性时域状态的有限性检查结果。
validation.all_passed = frequency_ok && mass_positive && stiffness_positive && static_ok && frequency_response_finite && simulation_finite; % 将全部自动检查合并为总体通过标志。
end % 结束自动验证函数。
