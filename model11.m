% =========================================================================
% D3RO 交通-配网协同规划模型 (最终珍藏版：全约束 + 全图表 + 全报告)
% 核心特性：
% 1. 油电混合交通流与渗透率 (mu_EV = 0.3)
% 2. 移动充电车最小驻留时间硬约束 (Min_Dwell_Time = 3) 防摇摆
% 3. 固定桩 & 移动车 双重决策依赖 (D3RO) McCormick 线性化
% 4. 9 大高质量论文图表与详细的控制台全景溯源报告
% =========================================================================
clear; clc; yalmip('clear');
fprintf('=== 开始构建 D3RO 交通-配网联合规划模型 (终极珍藏版) ===\n');

%% 1. 自动调用底层文件获取配电网数据
[baseMVA, Bus, Branch, Oltc, Cap, Pv_data, essL] = case33_1();
[PQ, PV_type, REF, NONE, BUS_I, BUS_TYPE, PD, QD, GS, BS, BUS_AREA, VM, VA, BASE_KV, ZONE, VMAX, VMIN] = idx_bus();
[F_BUS, T_BUS, BR_R, BR_X, BR_B, RATE_A, RATE_B, RATE_C, TAP, SHIFT, BR_STATUS] = idx_brch();
[pv_bus, rate_S] = idx_Pv(); 
[BUS_CAP, BASE_CAP, MAX_CAPNUM] = idx_cap();

Branch(:, BR_R) = Branch(:, BR_R) * 0.4; 
Branch(:, BR_X) = Branch(:, BR_X) * 0.4; 
Bus(:, VMAX) = 1.06; Bus(:, VMIN) = 0.90; 
num_power_nodes = size(Bus, 1); num_branches = size(Branch, 1); S_base = baseMVA; T = 24; 

load_patterns = [0.55; 0.52; 0.50; 0.48; 0.50; 0.55; 0.65; 0.80; 0.90; 0.95; 0.98; 0.95; 0.92; 0.90; 0.88; 0.90; 0.95; 1.00; 0.98; 0.95; 0.85; 0.75; 0.65; 0.60];
P_load_base_pu = (Bus(:, PD) * load_patterns') / S_base; 
Q_load_base_pu = (Bus(:, QD) * load_patterns') / S_base; 

S_pv_max_pu = zeros(num_power_nodes, 1);
for i = 1:size(Pv_data, 1), S_pv_max_pu(Pv_data(i, pv_bus)) = Pv_data(i, rate_S) / S_base; end
P_pv_max_pu = S_pv_max_pu * 0.95; 
pv_profile = [0 0 0 0 0 0 0.1 0.4 0.7 0.9 1.0 1.0 0.9 0.7 0.4 0.1 0 0 0 0 0 0 0 0];

%% 2. Sioux Falls 10节点 核心区交通网络拓扑建模
num_traffic_nodes = 10; M = 3; Nif_max = 60; 
T2P_Map = [2, 5, 8, 12, 16, 20, 24, 27, 30, 32]; 

SF_s = [1 1 1 1 2 3 4 4 5 6 7 8 8 9]; 
SF_t = [2 4 5 6 3 4 7 10 6 7 8 9 10 10];
SF_Graph = graph(SF_s, SF_t, ones(1,length(SF_s)), 10); 
A_SF = adjacency(SF_Graph); dist_matrix = distances(SF_Graph); 

Cost_Cf_pile = 400; Cost_Cf_land = 100; Area_i = 10; Cost_Cm_veh = 300; Cost_Cm_battery = 100; 
Cost_Cm_move = 1; Price_charge = 1.5; Cost_time = 50; Cost_degradation = 0.1; Cost_Cf_op = 50; Cost_Cm_op = 50;
Cost_loss_penalty = 600; Penalty_voltage = 8000; Penalty_unmet = 15000; P_charge_rate = 0.08; 

% =========================================================================
% ★ 油电混合交通流与渗透率引入
% =========================================================================
mu_EV = 0.30; % 设定当前路网的电动汽车渗透率为 30% 

num_scenarios = 5; xi_s = [0.5, 0.8, 1.0, 1.2, 1.5]; zeta_s_factor = [-0.2, -0.1, 0, 0.1, 0.2]; 
prof_office = [0.1*ones(1,8), 1.0*ones(1,9), 0.2*ones(1,7)]; 
prof_resid  = [0.8*ones(1,7), 0.1*ones(1,10), 1.0*ones(1,7)];

Total_Traffic_Base = zeros(num_traffic_nodes, T); 
cbd_nodes = [8, 9, 10]; trans_nodes = [4, 5, 6, 7]; resid_nodes = [1, 2, 3];        
for i = cbd_nodes, Total_Traffic_Base(i,:) = (1.2 / mu_EV) * prof_office; end
for i = trans_nodes, Total_Traffic_Base(i,:) = (0.6 / mu_EV) * (prof_office + prof_resid)/2; end
for i = resid_nodes, Total_Traffic_Base(i,:) = (0.8 / mu_EV) * prof_resid; end
BaseDemand = Total_Traffic_Base * mu_EV; 

%% 3. 第一阶段：基础设施投资与移动车轨迹变量
num_bits = 6; 
u_if = binvar(num_traffic_nodes, num_bits); Nif = intvar(num_traffic_nodes, 1);
y_mit = binvar(M, num_traffic_nodes, T); z_trans_mij = binvar(M, num_traffic_nodes, num_traffic_nodes, T, 'full'); 

%% 4. 第二阶段：运行与对偶 McCormick 变量
D_charge = sdpvar(num_traffic_nodes, T, num_scenarios); D_target = sdpvar(num_traffic_nodes, T, num_scenarios); D_unmet = sdpvar(num_traffic_nodes, T, num_scenarios); 
P_fixed_grid = sdpvar(num_traffic_nodes, T, num_scenarios); E_mt = sdpvar(M, T+1, num_scenarios); 
P_msch_node = sdpvar(M, num_traffic_nodes, T, num_scenarios); P_msdi_node = sdpvar(M, num_traffic_nodes, T, num_scenarios); 
a_pv = sdpvar(num_power_nodes, T, num_scenarios); P_pv = sdpvar(num_power_nodes, T, num_scenarios); Q_pv = sdpvar(num_power_nodes, T, num_scenarios); 
P_line = sdpvar(num_branches, T, num_scenarios); Q_line = sdpvar(num_branches, T, num_scenarios); U_sq = sdpvar(num_power_nodes, T, num_scenarios); 
P_root = sdpvar(1, T, num_scenarios); Q_root = sdpvar(1, T, num_scenarios); Slack_U_min = sdpvar(num_power_nodes, T, num_scenarios); Slack_U_max = sdpvar(num_power_nodes, T, num_scenarios);
lambda_dual = sdpvar(1, 1); 
alpha_pos = sdpvar(num_traffic_nodes, T); alpha_neg = sdpvar(num_traffic_nodes, T); beta_pos = sdpvar(num_traffic_nodes, T); beta_neg = sdpvar(num_traffic_nodes, T); 
alpha_pv_pos = sdpvar(num_power_nodes, T); alpha_pv_neg = sdpvar(num_power_nodes, T); beta_pv_pos = sdpvar(num_power_nodes, T); beta_pv_neg = sdpvar(num_power_nodes, T);

% 决策依赖 McCormick 辅助变量
w_pos_b = sdpvar(num_traffic_nodes, T, num_bits); w_neg_b = sdpvar(num_traffic_nodes, T, num_bits); z_pos_b = sdpvar(num_traffic_nodes, T, num_bits); z_neg_b = sdpvar(num_traffic_nodes, T, num_bits);
w_pos_y = sdpvar(M, num_traffic_nodes, T); w_neg_y = sdpvar(M, num_traffic_nodes, T); z_pos_y = sdpvar(M, num_traffic_nodes, T); z_neg_y = sdpvar(M, num_traffic_nodes, T);

Cost_op_s = sdpvar(num_scenarios, 1); Cost_user_s = sdpvar(num_scenarios, 1); Cost_cong_s = sdpvar(num_scenarios, 1); tapc = intvar(size(Cap, 1), T, num_scenarios);

%% ==================== 约束条件组装 ====================
Constraints = [alpha_pv_pos >= 0, alpha_pv_neg >= 0, beta_pv_pos >= 0, beta_pv_neg >= 0, alpha_pos >= 0, alpha_neg >= 0, beta_pos >= 0, beta_neg >= 0];

for c = 1:size(Cap, 1), Constraints = [Constraints, 0 <= tapc(c,:,:) <= Cap(c, MAX_CAPNUM)]; end
for i = 1:num_traffic_nodes, Constraints = [Constraints, Nif(i) == u_if(i,1)*1 + u_if(i,2)*2 + u_if(i,3)*4 + u_if(i,4)*8 + u_if(i,5)*16 + u_if(i,6)*32, Nif(i) <= Nif_max]; end

for m = 1:M
    for t = 1:T
        Constraints = [Constraints, sum(y_mit(m, :, t)) == 1]; 
        for i = 1:num_traffic_nodes
            Constraints = [Constraints, sum(z_trans_mij(m, i, :, t)) == y_mit(m, i, t)];
            if t < T, Constraints = [Constraints, sum(z_trans_mij(m, :, i, t)) == y_mit(m, i, t+1)]; end
            for j = 1:num_traffic_nodes, if i ~= j && A_SF(i,j) == 0, Constraints = [Constraints, z_trans_mij(m, i, j, t) == 0]; end, end
        end
    end
end

% =========================================================================
% ★★★ 新增硬约束：移动车最小驻留时间 (Minimum Dwell Time) ★★★
% =========================================================================
Min_Dwell_Time = 3; % 设定：一旦到达某个节点，必须至少待满 3 个小时

for m = 1:M
    for i = 1:num_traffic_nodes
        for t = 2:T
            % 状态转移判定：如果 t 时刻相较于 t-1 时刻由 0 变 1，说明是刚刚"抵达"
            % 此时要求后续的 Min_Dwell_Time 个时段内，状态 y 必须强制保持为 1
            for tau = t : min(t + Min_Dwell_Time - 1, T)
                Constraints = [Constraints, y_mit(m,i,t) - y_mit(m,i,t-1) <= y_mit(m,i,tau)];
            end
        end
    end
end
% =========================================================================

Big_M = 1500; 
for i = 1:num_traffic_nodes
    for t = 1:T
        % 固定桩包络
        for b = 1:num_bits
            u = u_if(i,b); 
            Constraints = [Constraints, 0 <= w_pos_b(i,t,b) <= Big_M * u, alpha_pos(i,t) - Big_M*(1-u) <= w_pos_b(i,t,b) <= alpha_pos(i,t)];
            Constraints = [Constraints, 0 <= w_neg_b(i,t,b) <= Big_M * u, alpha_neg(i,t) - Big_M*(1-u) <= w_neg_b(i,t,b) <= alpha_neg(i,t)];
            Constraints = [Constraints, 0 <= z_pos_b(i,t,b) <= Big_M * u, beta_pos(i,t) - Big_M*(1-u) <= z_pos_b(i,t,b) <= beta_pos(i,t)];
            Constraints = [Constraints, 0 <= z_neg_b(i,t,b) <= Big_M * u, beta_neg(i,t) - Big_M*(1-u) <= z_neg_b(i,t,b) <= beta_neg(i,t)];
        end
        % 移动桩包络
        for m = 1:M
            y_u = y_mit(m,i,t);
            Constraints = [Constraints, 0 <= w_pos_y(m,i,t) <= Big_M * y_u, alpha_pos(i,t) - Big_M*(1-y_u) <= w_pos_y(m,i,t) <= alpha_pos(i,t)];
            Constraints = [Constraints, 0 <= w_neg_y(m,i,t) <= Big_M * y_u, alpha_neg(i,t) - Big_M*(1-y_u) <= w_neg_y(m,i,t) <= alpha_neg(i,t)];
            Constraints = [Constraints, 0 <= z_pos_y(m,i,t) <= Big_M * y_u, beta_pos(i,t) - Big_M*(1-y_u) <= z_pos_y(m,i,t) <= beta_pos(i,t)];
            Constraints = [Constraints, 0 <= z_neg_y(m,i,t) <= Big_M * y_u, beta_neg(i,t) - Big_M*(1-y_u) <= z_neg_y(m,i,t) <= beta_neg(i,t)];
        end
    end
end

for s = 1:num_scenarios
    dual_expr = lambda_dual;
    for i = 1:num_traffic_nodes
        for t = 1:T, xi_val = Total_Traffic_Base(i,t) * xi_s(s) * mu_EV; dual_expr = dual_expr + xi_val * (alpha_pos(i,t) - alpha_neg(i,t)) + (xi_val^2) * (beta_pos(i,t) - beta_neg(i,t)); end
    end
    for p = 1:num_power_nodes
        if S_pv_max_pu(p) > 0
            for t = 1:T, P_f = P_pv_max_pu(p) * pv_profile(t); if P_f > 1e-4, zeta_val = P_f * zeta_s_factor(s); dual_expr = dual_expr + zeta_val * (alpha_pv_pos(p,t) - alpha_pv_neg(p,t)) + (zeta_val^2) * (beta_pv_pos(p,t) - beta_pv_neg(p,t)); end, end
        end
    end
    Constraints = [Constraints, dual_expr >= Cost_op_s(s) + Cost_user_s(s) + Cost_cong_s(s)];
end

E_max = 1.0; E_min = 0.05; e_move = 0.001; P_m_max = 0.25;  
guns_per_mcs = round(P_m_max / P_charge_rate); 

for s = 1:num_scenarios
    scenario_grid_cost = 0; total_dist_s = 0;
    for t = 1:T
        for i = 1:num_traffic_nodes
            for m = 1:M
                Constraints = [Constraints, 0 <= P_msch_node(m,i,t,s) <= P_m_max * z_trans_mij(m,i,i,t), 0 <= P_msdi_node(m,i,t,s) <= P_m_max * z_trans_mij(m,i,i,t)]; 
            end
            Constraints = [Constraints, 0 <= P_fixed_grid(i,t,s) <= Nif(i) * P_charge_rate];
            Constraints = [Constraints, D_charge(i,t,s) == P_fixed_grid(i,t,s) + sum(P_msch_node(:,i,t,s))]; 
            
            D_target(i,t,s) = Total_Traffic_Base(i,t) * xi_s(s) * mu_EV; 
            Constraints = [Constraints, D_charge(i,t,s) <= D_target(i,t,s), D_unmet(i,t,s) >= D_target(i,t,s) - D_charge(i,t,s), D_unmet(i,t,s) >= 0];
        end
        
        for m = 1:M
            tot_msch = sum(P_msch_node(m,:,t,s)); tot_msdi = sum(P_msdi_node(m,:,t,s)); move_loss_energy = 0;
            for i = 1:num_traffic_nodes
                for j = 1:num_traffic_nodes, if i ~= j && A_SF(i,j) == 1, move_loss_energy = move_loss_energy + z_trans_mij(m,i,j,t) * dist_matrix(i,j) * e_move; total_dist_s = total_dist_s + z_trans_mij(m,i,j,t) * dist_matrix(i,j); end, end
            end
            Constraints = [Constraints, E_mt(m, t+1, s) == E_mt(m, t, s) + tot_msdi*0.96 - tot_msch/0.96 - move_loss_energy];
            Constraints = [Constraints, E_min <= E_mt(m, t+1, s) <= E_max];
        end
        if t==1, for m=1:M, Constraints = [Constraints, E_mt(m,1,s) == 0.5*E_max]; end; end 
        
        Constraints = [Constraints, Oltc(2)^2 <= U_sq(1, t, s) <= Oltc(3)^2, 0 <= P_root(1, t, s) <= 20.0 / S_base, -10.0/S_base <= Q_root(1, t, s) <= 20.0 / S_base];
        for p = 1:num_power_nodes
            Constraints = [Constraints, Slack_U_min(p,t,s) >= 0, Slack_U_max(p,t,s) >= 0];
            Constraints = [Constraints, Bus(p,VMIN)^2 - Slack_U_min(p,t,s) <= U_sq(p,t,s) <= Bus(p,VMAX)^2 + Slack_U_max(p,t,s), 0 <= a_pv(p,t,s) <= 1]; 
            P_f = P_pv_max_pu(p) * pv_profile(t); P_actual_s = max(0, P_f + P_f * zeta_s_factor(s)); S_limit = P_actual_s * (1 - a_pv(p,t,s)); 
            if S_pv_max_pu(p) > 0
                Constraints = [Constraints, P_pv(p,t,s) <= S_limit, P_pv(p,t,s) >= 0, Q_pv(p,t,s) <= 1.0 * S_limit, Q_pv(p,t,s) >= -1.0 * S_limit];
                Constraints = [Constraints, P_pv(p,t,s) + Q_pv(p,t,s) <= 1.6 * S_limit, P_pv(p,t,s) - Q_pv(p,t,s) <= 1.6 * S_limit];
            else
                Constraints = [Constraints, P_pv(p,t,s) == 0, Q_pv(p,t,s) == 0];
            end
            P_net_inject = P_pv(p,t,s) - P_load_base_pu(p,t); Q_net_inject = Q_pv(p,t,s) - Q_load_base_pu(p,t);
            traffic_idx = find(T2P_Map == p); if ~isempty(traffic_idx), P_net_inject = P_net_inject - P_fixed_grid(traffic_idx,t,s)/S_base - sum(P_msdi_node(:,traffic_idx,t,s))/S_base; end
            cap_idx = find(Cap(:, BUS_CAP) == p); if ~isempty(cap_idx), Q_net_inject = Q_net_inject + tapc(cap_idx, t, s) * (Cap(cap_idx, BASE_CAP) / S_base); end
            branches_in = find(Branch(:, T_BUS) == p); branches_out = find(Branch(:, F_BUS) == p);
            if p == 1, Constraints = [Constraints, P_root(1,t,s) - sum(P_line(branches_out, t, s)) == -P_net_inject, Q_root(1,t,s) - sum(Q_line(branches_out, t, s)) == -Q_net_inject];
            else, Constraints = [Constraints, sum(P_line(branches_in, t, s)) - sum(P_line(branches_out, t, s)) == -P_net_inject, sum(Q_line(branches_in, t, s)) - sum(Q_line(branches_out, t, s)) == -Q_net_inject]; end
        end
        for k = 1:num_branches
            node_f = Branch(k, F_BUS); node_t = Branch(k, T_BUS); r_l = Branch(k, BR_R); x_l = Branch(k, BR_X);
            Constraints = [Constraints, U_sq(node_t, t, s) == U_sq(node_f, t, s) - 2*(r_l*P_line(k,t,s) + x_l*Q_line(k,t,s))];
        end
        scenario_grid_cost = scenario_grid_cost + (P_root(1,t,s) * S_base) * Cost_loss_penalty + Penalty_voltage * sum(Slack_U_min(:,t,s) + Slack_U_max(:,t,s)); 
    end
    Op_cost_base = sum(Nif) * Cost_Cf_op + M * Cost_Cm_op + total_dist_s * Cost_Cm_move; Constraints = [Constraints, Cost_op_s(s) == scenario_grid_cost + Op_cost_base];
    C_user_charge = sum(sum(D_charge(:,:,s))) * Price_charge * 1000; C_user_deg = sum(sum(D_charge(:,:,s))) * Cost_degradation * 1000; C_user_wait = sum(sum(D_unmet(:,:,s))) * Cost_time * 10 + sum(sum(D_unmet(:,:,s))) * Penalty_unmet; 
    Constraints = [Constraints, Cost_user_s(s) == C_user_charge + C_user_deg + C_user_wait]; 
    total_traffic_demand = sum(sum(Total_Traffic_Base)) * xi_s(s); Constraints = [Constraints, Cost_cong_s(s) == total_traffic_demand * 1.5 * Cost_time];
end

%% 5. 主目标函数与求解
D3RO_Objective = lambda_dual; eps_v_val = 0.05; delta_mu_i = 0.006; delta_v_i = 0.001; eps_pv_mu = 0.02; eps_pv_S_max = 1.05; eps_pv_S_min = 0.95; 
for i = 1:num_traffic_nodes
    for t = 1:T
        mu_0 = Total_Traffic_Base(i,t) * mu_EV; eps_mu = 0.1 * mu_0; v_0 = 1.01 * (mu_0^2); 
        D3RO_Objective = D3RO_Objective + (mu_0 + eps_mu)*alpha_pos(i,t) - (mu_0 - eps_mu)*alpha_neg(i,t) + v_0*(1 + eps_v_val)*beta_pos(i,t) - v_0*(1 - eps_v_val)*beta_neg(i,t);
        
        w_pos_sum = sum(w_pos_b(i,t,:) .* reshape(2.^(0:num_bits-1), 1, 1, [])) + guns_per_mcs * sum(w_pos_y(:,i,t)); 
        w_neg_sum = sum(w_neg_b(i,t,:) .* reshape(2.^(0:num_bits-1), 1, 1, [])) + guns_per_mcs * sum(w_neg_y(:,i,t));
        z_pos_sum = sum(z_pos_b(i,t,:) .* reshape(2.^(0:num_bits-1), 1, 1, [])) + guns_per_mcs * sum(z_pos_y(:,i,t)); 
        z_neg_sum = sum(z_neg_b(i,t,:) .* reshape(2.^(0:num_bits-1), 1, 1, [])) + guns_per_mcs * sum(z_neg_y(:,i,t));
        
        D3RO_Objective = D3RO_Objective + delta_mu_i * (w_pos_sum - w_neg_sum) + v_0 * delta_v_i * ((1 + eps_v_val)*z_pos_sum - (1 - eps_v_val)*z_neg_sum);
    end
end
for p = 1:num_power_nodes
    if S_pv_max_pu(p) > 0
        for t = 1:T, P_f = P_pv_max_pu(p) * pv_profile(t); if P_f > 1e-4, mu_pv = 0; eps_mu_pv = eps_pv_mu * P_f; S_pv = (0.1 * P_f)^2; D3RO_Objective = D3RO_Objective + (mu_pv + eps_mu_pv) * alpha_pv_pos(p,t) - (mu_pv - eps_mu_pv) * alpha_pv_neg(p,t) + (S_pv * eps_pv_S_max) * beta_pv_pos(p,t) - (S_pv * eps_pv_S_min) * beta_pv_neg(p,t); else, Constraints = [Constraints, alpha_pv_pos(p,t) == 0, alpha_pv_neg(p,t) == 0, beta_pv_pos(p,t) == 0, beta_pv_neg(p,t) == 0]; end, end
    else
        for t = 1:T, Constraints = [Constraints, alpha_pv_pos(p,t) == 0, alpha_pv_neg(p,t) == 0, beta_pv_pos(p,t) == 0, beta_pv_neg(p,t) == 0]; end
    end
end
Objective = sum(Nif) * Cost_Cf_pile + sum(Nif) * Area_i * Cost_Cf_land + M * Cost_Cm_veh + M * Cost_Cm_battery + D3RO_Objective;

fprintf('模型配置完毕(已引入驻留时间约束与混合交通流)。正在调用 Gurobi 求解...\n');
ops = sdpsettings('solver', 'gurobi', 'verbose', 0, 'debug', 0); ops.gurobi.MIPGap = 0.05; ops.gurobi.TimeLimit = 800; 
sol = optimize(Constraints, Objective, ops);

%% =========================================================================
%% 6. 高级结果提取、数据报告打印 与 所有图表绘制 (无缩减的完全展示版)
%% =========================================================================
if sol.problem == 0
    % 核心变量提取
    costs_all = value(Cost_op_s) + value(Cost_user_s) + value(Cost_cong_s); [~, worst_s] = max(costs_all);
    final_Nif = round(value(Nif)); val_z = round(value(z_trans_mij)); val_y = round(value(y_mit));
    active_stations = sum(final_Nif > 0);
    
    val_D_target = value(D_target(:,:,worst_s));
    val_P_fixed = value(P_fixed_grid(:,:,worst_s));
    val_P_msch = zeros(num_traffic_nodes, T); val_P_msdi = zeros(num_traffic_nodes, T);
    for m = 1:M
        val_P_msch = val_P_msch + squeeze(value(P_msch_node(m,:,:,worst_s))); 
        val_P_msdi = val_P_msdi + squeeze(value(P_msdi_node(m,:,:,worst_s)));
    end

    % 里程精确计算
    total_driven_km = 0;
    for m=1:M
        for t=1:T
            for i=1:num_traffic_nodes
                for j=1:num_traffic_nodes
                    if i~=j && val_z(m,i,j,t) == 1
                        total_driven_km = total_driven_km + dist_matrix(i,j); 
                    end
                end
            end
        end
    end

    % -------------------------------------------------------------------------
    % 报告 1：终端数据超级看板 
    % -------------------------------------------------------------------------
    fprintf('\n========================================================================\n');
    fprintf('     《小论文算例分析：混合交通流 + 最小驻留时间 (mu=%.0f%%)》\n', mu_EV*100);
    fprintf('========================================================================\n');
    
    fprintf('【一、 经济性与成本核算 (单位: 元)】\n');
    fprintf('  ├─ 总系统成本 (全局极大极小值)  : %.2f\n', value(Objective));
    fprintf('  ├─ 第一阶段：基础设施总投资     : %.2f\n', value(sum(Nif) * Cost_Cf_pile + sum(Nif) * Area_i * Cost_Cf_land + M * Cost_Cm_veh + M * Cost_Cm_battery));
    fprintf('  ├─ 第二阶段：系统综合运行成本   : %.2f\n', value(Cost_op_s(worst_s)));
    fprintf('  ├─ 第二阶段：用户综合体验成本   : %.2f\n', value(Cost_user_s(worst_s)));
    fprintf('  └─ 第二阶段：路网拥堵代理成本   : %.2f\n', value(Cost_cong_s(worst_s)));

    fprintf('\n【二、 基础设施配置与调度明细】\n');
    fprintf('  ├─ 建设固定充电站总数       : %d 个站点 (共 %d 台固定桩)\n', active_stations, sum(final_Nif));
    for i = 1:num_traffic_nodes
        if final_Nif(i) > 0
            fprintf('  │    └─ 节点 %02d : 配置固定桩 %d 台\n', i, final_Nif(i));
        end
    end
    fprintf('  ├─ 移动充电车调度总里程     : %.2f km\n', total_driven_km);
    
    % ★★★ 在控制台打印具体的移动车调度轨迹 ★★★
    fprintf('  └─ 移动充电车具体时空轨迹溯源 (已开启最少 %d 小时驻留硬约束):\n', Min_Dwell_Time);
    for m = 1:M
        start_node = find(val_y(m,:,1)==1);
        if isempty(start_node), start_node = 0; end
        fprintf('       [移动车 %d] 初始起步位置: 节点 %d\n', m, start_node);
        for t = 1:T
            curr_node = find(val_y(m,:,t)==1);
            if isempty(curr_node), continue; end
            move_to = find(val_z(m, curr_node, :, t) == 1);
            if ~isempty(move_to) && move_to ~= curr_node
                fprintf('         └─ [第 %02d 时段]: 发生移动 -> 从 节点 %d 驶往 节点 %d (路途耗时1h, 期间不供电)\n', t, curr_node, move_to);
            end
        end
    end

    total_target = sum(sum(value(D_target(:,:,worst_s)))); total_charge = sum(sum(value(D_charge(:,:,worst_s)))); total_unmet = sum(sum(value(D_unmet(:,:,worst_s))));
    fprintf('\n【三、 交通网充电服务状态 (最劣场景 S=%d)】\n', worst_s);
    fprintf('  ├─ 路网实际通行总混合车流量 : %.4f MW (含油车与电车当量)\n', sum(Total_Traffic_Base(:)) * xi_s(worst_s));
    fprintf('  ├─ 实际电动汽车充电总需求   : %.4f MW (受渗透率 mu_EV=%.0f%% 影响)\n', total_target, mu_EV*100);
    fprintf('  ├─ 实际成功满足的总充电量   : %.4f MW\n', total_charge);
    fprintf('  └─ 排队等待/未满足的充电量  : %.4f MW\n', total_unmet);

    pv_nodes_idx = find(S_pv_max_pu > 0); total_pv_potential = 0;
    for i = 1:length(pv_nodes_idx)
        p = pv_nodes_idx(i); 
        for t = 1:T
            P_f = P_pv_max_pu(p) * pv_profile(t);
            P_actual_s = max(0, P_f + P_f * zeta_s_factor(worst_s));
            total_pv_potential = total_pv_potential + P_actual_s * S_base;
        end
    end
    total_pv_actual = sum(value(P_pv(pv_nodes_idx, :, worst_s)), 'all') * S_base; 
    curtailed_pv = total_pv_potential - total_pv_actual;
    if total_pv_potential > 0, pv_util_rate = (total_pv_actual / total_pv_potential) * 100; else, pv_util_rate = 0; end

    fprintf('\n【四、 新能源消纳率专项评估】\n');
    fprintf('  ├─ 光伏理论最大可发电量     : %.4f MWh\n', total_pv_potential);
    fprintf('  ├─ 光伏实际并网利用电量     : %.4f MWh\n', total_pv_actual);
    fprintf('  ├─ 弃光量 (受电压/容量限制) : %.4f MWh\n', curtailed_pv);
    fprintf('  └─ ★ 综合新能源消纳率      : %.2f%%\n', pv_util_rate);

    val_U = sqrt(value(U_sq(:,:,worst_s)));
    fprintf('\n【五、 配电网安全运行指标】\n');
    fprintf('  ├─ 最劣场景最高节点电压     : %.4f p.u. (安全上限: 1.06)\n', max(val_U, [], 'all'));
    fprintf('  └─ 最劣场景最低节点电压     : %.4f p.u. (安全下限: 0.90)\n', min(val_U, [], 'all'));
    try 
        val_tapc = round(value(tapc(:,:,worst_s))); 
        fprintf('  └─ 全天无功补偿(Cap)动作次数: %d 次\n', sum(val_tapc > 0, 'all'));
    catch
    end
    fprintf('========================================================================\n');

    % -------------------------------------------------------------------------
    % 图表绘制区 (全面展开版：包含全部 9 大高精度科研图表)
    % -------------------------------------------------------------------------
    color_target = [0.15 0.15 0.15]; color_fixed = [0.20 0.60 0.86]; 
    color_msch = [0.90 0.35 0.38]; color_msdi = [0.35 0.70 0.35]; 
    color_pv_use = [0.95 0.75 0.20]; color_pv_cut = [0.70 0.70 0.70];
    
    % 【图 1】：固定站配置柱状图
    figure('Name', '1_固定充电站配置图', 'Position', [50, 100, 500, 300]);
    bar(1:num_traffic_nodes, final_Nif, 'FaceColor', color_fixed);
    xlabel('Sioux Falls 节点 ID', 'FontWeight', 'bold'); 
    ylabel('充电桩数量', 'FontWeight', 'bold'); 
    title('固定充电站建设方案'); grid on;
    
    % 【图 2】：移动车时空轨迹图 (带防重叠视觉偏移 Jitter)
    figure('Name', '2_移动充电车时空轨迹', 'Position', [100, 150, 600, 350]); hold on; grid on; colors = lines(M);
    for m = 1:M
        t_seq = 1:T; node_seq = zeros(1, T); 
        for t = 1:T
            loc = find(val_y(m,:,t)==1); 
            if ~isempty(loc), node_seq(t)=loc(1); else, node_seq(t)=nan; end
        end
        offset = (m - (M+1)/2) * 0.15; 
        plot_node_seq = node_seq + offset; 
        
        for t = 1:T-1
            if node_seq(t) == node_seq(t+1)
                plot([t, t+1], [plot_node_seq(t), plot_node_seq(t+1)], '-', 'Color', colors(m,:), 'LineWidth', 2.5);
            else
                plot([t, t+1], [plot_node_seq(t), plot_node_seq(t+1)], '--', 'Color', colors(m,:), 'LineWidth', 1.5); 
            end
        end
        plot(t_seq, plot_node_seq, 'o', 'Color', colors(m,:), 'MarkerFaceColor', 'w', 'MarkerSize', 6, 'DisplayName', ['移动车 ', num2str(m)]);
    end
    xlabel('时间 (Hour)', 'FontWeight', 'bold'); ylabel('节点 ID', 'FontWeight', 'bold'); 
    title(sprintf('移动充电车时空调度轨迹 (最小驻留: %dh)', Min_Dwell_Time)); 
    xlim([1 24]); ylim([0.5 num_traffic_nodes+0.5]); 
    set(gca, 'YTick', 1:num_traffic_nodes); legend('Location', 'best');

    % 【图 3】：系统功率平衡曲线图
    figure('Name', '3_系统功率平衡图', 'Position', [150, 200, 700, 400]); hold on; grid on;
    P_grid_import = squeeze(value(P_root(1,:,worst_s))) * S_base; 
    P_pv_total = sum(value(P_pv(:,:,worst_s)), 1) * S_base; 
    P_base_load = sum(P_load_base_pu, 1) * S_base; 
    P_EV_total = sum(val_P_fixed, 1) + sum(val_P_msdi, 1); P_EV_total = squeeze(P_EV_total)';
    
    plot(1:24, P_base_load, 'k--', 'LineWidth', 2, 'DisplayName', '电网常规基础负荷'); 
    plot(1:24, P_base_load + P_EV_total, 'r-', 'LineWidth', 2, 'DisplayName', '叠加EV充电后总负荷');
    bar(1:24, P_pv_total, 0.6, 'FaceColor', color_pv_use, 'EdgeColor', 'none', 'DisplayName', '光伏实际并网发电量'); 
    plot(1:24, P_grid_import, 'b-', 'LineWidth', 1.5, 'DisplayName', '向主网实际购电量');
    xlabel('时间 (h)', 'FontWeight', 'bold'); ylabel('有功功率 (MW)', 'FontWeight', 'bold'); 
    title('配网综合有功功率平衡与负荷曲线'); legend('Location', 'best'); xlim([1 24]);

    % 【图 4】：移动车SOC流转动态曲线图
    figure('Name', '4_移动车 SOC 动态变化', 'Position', [200, 250, 600, 350]); hold on; grid on; 
    val_E_mt = value(E_mt(:,:,worst_s));
    for m = 1:M
        plot(1:25, val_E_mt(m,:), '-o', 'Color', colors(m,:), 'LineWidth', 2, 'MarkerFaceColor', 'w', 'DisplayName', ['移动车 ', num2str(m)]); 
    end
    yline(E_max, 'r--', '电池上限', 'LineWidth', 1.5, 'LabelHorizontalAlignment', 'left'); 
    yline(E_min, 'k--', '电池下限', 'LineWidth', 1.5, 'LabelHorizontalAlignment', 'left'); 
    xlabel('时间 (h)', 'FontWeight', 'bold'); ylabel('电池剩余能量 (MWh)', 'FontWeight', 'bold'); 
    title('移动充电车电池状态 (SOC) 全天动态流转'); xlim([1 25]); legend('Location', 'best');

    % 【图 5】：配网安全电压包络图
    figure('Name', '5_配电网节点电压分布', 'Position', [250, 300, 600, 350]); hold on; grid on;
    plot(1:24, val_U', 'Color', [0.6 0.6 0.6 0.5], 'LineWidth', 1); 
    plot(1:24, mean(val_U, 1), 'b-', 'LineWidth', 3, 'DisplayName', '全网节点平均电压');
    plot(1:24, min(val_U, [], 1), 'r--', 'LineWidth', 2, 'DisplayName', '全网最低节点电压'); 
    plot(1:24, max(val_U, [], 1), 'g--', 'LineWidth', 2, 'DisplayName', '全网最高节点电压');
    yline(1.06, 'k-', '安全上限 1.06', 'LineWidth', 1.5); yline(0.90, 'k-', '安全下限 0.90', 'LineWidth', 1.5);
    xlabel('时间 (h)', 'FontWeight', 'bold'); ylabel('标幺值电压 (p.u.)', 'FontWeight', 'bold'); 
    title('IEEE-33 配电网全天节点电压越限越界核查'); xlim([1 24]); legend('Location', 'best');

    % 【图 6】：光伏消纳与弃光分析图
    figure('Name', '6_光伏消纳详情', 'Position', [300, 350, 700, 350]); hold on; grid on;
    pv_actual_arr = zeros(length(pv_nodes_idx), 1); 
    pv_curt_arr = zeros(length(pv_nodes_idx), 1); 
    pv_util_arr = zeros(length(pv_nodes_idx), 1);
    for i = 1:length(pv_nodes_idx)
        p = pv_nodes_idx(i); node_potential_s = 0;
        for t = 1:T
            P_f = P_pv_max_pu(p) * pv_profile(t); 
            node_potential_s = node_potential_s + max(0, P_f + P_f * zeta_s_factor(worst_s)) * S_base; 
        end
        node_actual = sum(value(P_pv(p, :, worst_s))) * S_base; 
        pv_actual_arr(i) = node_actual; 
        pv_curt_arr(i) = node_potential_s - node_actual; 
        if node_potential_s > 0, pv_util_arr(i) = (node_actual / node_potential_s) * 100; end
    end
    b_PV = bar(1:length(pv_nodes_idx), [pv_actual_arr, pv_curt_arr], 0.6, 'stacked'); 
    b_PV(1).FaceColor = color_pv_use; b_PV(2).FaceColor = color_pv_cut; 
    for i = 1:length(pv_nodes_idx)
        text(i, pv_actual_arr(i)+pv_curt_arr(i)+0.05*max(pv_actual_arr+pv_curt_arr), sprintf('%.1f%%', pv_util_arr(i)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', 'k'); 
    end
    xlabel('并网节点 ID'); ylabel('发电量 (MWh)'); 
    title(sprintf('光伏实际并网量 vs 弃光量 (最劣场景 S=%d)', worst_s)); 
    set(gca, 'XTick', 1:length(pv_nodes_idx), 'XTickLabel', string(pv_nodes_idx')); legend('利用电量', '弃光电量');

    % 【图 7】：全网时空排队热力图
    figure('Name', '7_全网排队与充电热力图', 'Position', [350, 400, 700, 350]); 
    try, EV_count_proxy = round(value(D_charge(:,:,worst_s)) / P_charge_rate); catch, EV_count_proxy=0; end
    imagesc(1:24, 1:num_traffic_nodes, EV_count_proxy); colorbar; colormap(parula); 
    xlabel('时间 (Hour)'); ylabel('交通节点 ID'); title('交通网各节点 24 小时在充车辆负荷热力分布');

    % 【图 8】：节点 10 (市中心 CBD) 交通-配网双视角支撑解耦图
    figure('Name', '8_节点10双视角拆解', 'Position', [400, 450, 800, 700]);
    target_A = val_D_target(10,:)'; p_fixed_A = val_P_fixed(10,:)'; 
    p_msch_A = val_P_msch(10,:)'; p_msdi_A = val_P_msdi(10,:)';
    
    subplot(2,1,1); hold on; grid on;
    b_A1 = bar(1:24, [p_fixed_A, p_msch_A], 0.7, 'stacked', 'EdgeColor', 'none'); 
    b_A1(1).FaceColor = color_fixed; b_A1(2).FaceColor = color_msch;
    p_A1 = plot(1:24, target_A, '-o', 'Color', color_target, 'LineWidth', 2, 'MarkerFaceColor', 'w');
    ylabel('功率 (MW)', 'FontWeight', 'bold'); title('交通侧：节点 10 (CBD) 目标电车充电需求满足情况', 'FontWeight', 'bold');
    legend([b_A1(1), b_A1(2), p_A1], {'固定桩出力', '移动车放电', '目标电车需求'}, 'Location', 'best'); xlim([0 25]); set(gca, 'XTick', 1:24);
    
    subplot(2,1,2); hold on; grid on;
    b_A2 = bar(1:24, [p_fixed_A, p_msdi_A], 0.7, 'stacked', 'EdgeColor', 'none'); 
    b_A2(1).FaceColor = color_fixed; b_A2(2).FaceColor = color_msdi; 
    p_A2 = plot(1:24, p_fixed_A + p_msdi_A, '-s', 'Color', 'k', 'LineWidth', 2, 'MarkerFaceColor', 'y');
    xlabel('时间 (Hour)', 'FontWeight', 'bold'); ylabel('功率 (MW)', 'FontWeight', 'bold'); title('电网侧：节点 10 实际对配电网抽电负荷', 'FontWeight', 'bold');
    legend([b_A2(1), b_A2(2), p_A2], {'固定桩抽电', '移动车自充', '配网感知总负荷'}, 'Location', 'best'); xlim([0 25]); set(gca, 'XTick', 1:24);
    
    % 【图 9】：节点 1 (外围住宅区) 交通-配网双视角支撑解耦图
    figure('Name', '9_节点1双视角拆解', 'Position', [450, 500, 800, 700]);
    target_B = val_D_target(1,:)'; p_fixed_B = val_P_fixed(1,:)'; 
    p_msch_B = val_P_msch(1,:)'; p_msdi_B = val_P_msdi(1,:)'; 
    
    subplot(2,1,1); hold on; grid on;
    b_B1 = bar(1:24, [p_fixed_B, p_msch_B], 0.7, 'stacked', 'EdgeColor', 'none'); 
    b_B1(1).FaceColor = color_fixed; b_B1(2).FaceColor = color_msch;
    p_B1 = plot(1:24, target_B, '-o', 'Color', color_target, 'LineWidth', 2, 'MarkerFaceColor', 'w');
    ylabel('功率 (MW)', 'FontWeight', 'bold'); title('交通侧：节点 1 (住宅区) 目标电车充电需求满足情况', 'FontWeight', 'bold');
    legend([b_B1(1), b_B1(2), p_B1], {'固定桩出力', '移动车放电', '目标电车需求'}, 'Location', 'best'); xlim([0 25]); set(gca, 'XTick', 1:24);
    
    subplot(2,1,2); hold on; grid on;
    b_B2 = bar(1:24, [p_fixed_B, p_msdi_B], 0.7, 'stacked', 'EdgeColor', 'none'); 
    b_B2(1).FaceColor = color_fixed; b_B2(2).FaceColor = color_msdi; 
    p_B2 = plot(1:24, p_fixed_B + p_msdi_B, '-s', 'Color', 'k', 'LineWidth', 2, 'MarkerFaceColor', 'y');
    xlabel('时间 (Hour)', 'FontWeight', 'bold'); ylabel('功率 (MW)', 'FontWeight', 'bold'); title('电网侧：节点 1 实际对配电网抽电负荷', 'FontWeight', 'bold');
    legend([b_B2(1), b_B2(2), p_B2], {'固定桩抽电', '移动车自充', '配网感知总负荷'}, 'Location', 'best'); xlim([0 25]); set(gca, 'XTick', 1:24);

else
    fprintf('\n求解异常：%s\n', sol.info);
end