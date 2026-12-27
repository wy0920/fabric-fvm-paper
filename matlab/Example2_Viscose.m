function Example2_Viscose(run_dry_front_check)
% =========================================================================
% Example 2: Four-Variable Coupled Simulation on a Pre-Wetted Viscose Batting
%
% Reproduces Table 5 and Figure 3 of:
%   "A Linearly Implicit Finite Volume Scheme with Convergence Analysis for
%    Coupled Heat and Moisture Transfer in Fabrics"
%
% Usage:
%   Example2_Viscose()       % reproduces Table 5 and Figure 3 (wet regime)
%   Example2_Viscose(true)   % also runs an optional dry-to-wet front check
%
% Outputs:
%   1) Reference physical diagnostics (M = Mr = 80, N = 1440, dt = 20 s)
%      verifying all four fields, bidirectional phase change and sorption,
%      exact radial mass conservation, and latent-heat consistency;
%   2) Table 5(a)-(b): Nested-mesh spatial/radial and temporal
%      self-convergence tables (discrete L^2, H^1, and space-radius norms);
%   3) Figure 3 saved to:
%      figs/Fig_Viscose_NonNorm_Coupled.{pdf,png}
% =========================================================================
if nargin < 1
    run_dry_front_check = false;
end

if ~exist('figs', 'dir')
    mkdir('figs');
end

%% 1. Physical and boundary parameters (SI units)
params = struct();
params.L     = 0.03;          % fabric thickness [m]
params.Rf    = 1.03e-5;       % fiber radius [m]
params.Te    = 8.0 * 3600.0;  % final time: 8 hours = 28800 [s]

params.eps0  = 0.951;         % dry-fabric porosity [-]
params.rho   = 1530.0;        % dry fiber density [kg/m^3]
params.rhow  = 1000.0;        % liquid water density [kg/m^3]
params.tau   = 1.15;          % pore tortuosity [-]
params.Da    = 2.5e-5;        % vapor diffusivity in air [m^2/s]
params.df    = 1.0e-16;       % intra-fiber moisture diffusivity [m^2/s]
params.Kx_mu = 5.21e-11;      % Darcy permeability-to-viscosity ratio [m^2/(Pa*s)]
params.Cva   = 1169.0;        % gas volumetric heat capacity [J/(m^3*K)]
params.Cvf   = 1.3e6;         % fiber volumetric heat capacity [J/(m^3*K)]
params.Cvw   = 4.2e6;         % water volumetric heat capacity [J/(m^3*K)]
params.kg    = 0.026;         % gas thermal conductivity [W/(m*K)]
params.kf    = 0.15;          % viscose fiber thermal conductivity [W/(m*K)]
params.kw    = 0.57;          % liquid water thermal conductivity [W/(m*K)]
params.lam   = 2.26e6;        % latent heat of phase change [J/kg]
params.E     = 2.4e-6;        % Hertz-Knudsen accommodation coefficient [-]

params.R_univ = 8.31446;      % [J/(mol*K)]
params.Mol    = 0.018015;     % [kg/mol]
params.Rv     = params.R_univ / params.Mol; % ~461.52 [J/(kg*K)]

params.Rt0   = 3.15e-2;       % [K*m^2/W]
params.Rt1   = 3.16e-2;       % [K*m^2/W]
params.ht    = 8.1;           % [W/(m^2*K)]
params.Rd0   = 64.99;         % [s/m]
params.Rd1   = 143.79;        % [s/m]
params.hc    = 0.137;         % [m/s]

params.F_surf   = 0.0728;          % water surface tension [N/m]
params.phi      = deg2rad(89.0);   % contact angle [rad]
params.beta_ang = deg2rad(30.0);   % mean capillary inclination [rad]
params.dc       = 2.0e-6;          % effective capillary diameter [m]
params.etaw     = 1.0e-3;          % liquid water viscosity [Pa*s]
params.dl_coeff = (params.F_surf * cos(params.phi) * (sin(params.beta_ang)^2) * params.dc) ...
                  / (20.0 * params.etaw * (params.eps0^(1/3)));

% Viscose GAB sorption isotherm (Ye et al. 2008, Fig. 3)
params.Wm = 0.042;
params.Cg = 25.0;
params.Kg = 0.85;

% Ambient conditions: smooth inner RH modulation 98% -> 92% around t = 4 h
params.Tin     = 308.16;      % 35.00 C [K]
params.Tenv    = 278.16;      %  5.00 C [K]
params.RHin_hi = 0.98;        % 98% (first half)
params.RH_drop = 0.06;        % smooth drop to 92% (second half)
params.RHenv   = 0.95;        % 95%
params.RH_init = 0.95;        % equilibrated initial fiber RH
params.Wt0_val = 0.15;        % strictly wet pre-wetted state

%% 2. Reference physical simulation (M=Mr=80, N=1440, dt=20s)
fprintf('=== Reference viscose batting simulation (M = Mr = 80, N = 1440, dt = 20 s) ===\n');
snap_hours = [0, 2, 4, 8];
snap_steps = round(snap_hours * 3600 / (params.Te / 1440));
t0 = tic;
[T_ref, Ca_ref, Wt_ref, Cfp_ref, diag_ref] = run_viscose_solver(80, 80, 1440, params, snap_steps);
fprintf('Elapsed time: %.2f s\n', toc(t0));

Wt_sat_limit = params.rhow * params.eps0 / (params.rho * (1.0 - params.eps0));
fprintf('Capillary coefficient d_l0     = %.4e m^2/s\n', params.dl_coeff);
fprintf('Free liquid water W_tilde      in [%.4f, %.4f] (pore saturation limit = %.2f)\n', ...
    diag_ref.min_Wt, diag_ref.max_Wt, Wt_sat_limit);
fprintf('Relative humidity RH           in [%.2f%%, %.2f%%]\n', ...
    100*diag_ref.min_RH, 100*diag_ref.max_RH);
fprintf('Phase-change rate Gamma_ce     in [%+.3e, %+.3e] kg/(m^3*s)\n', ...
    diag_ref.min_Gce, diag_ref.max_Gce);
fprintf('Gamma_ce at t = 8 h            in [%+.3e, %+.3e] kg/(m^3*s)\n', ...
    min(diag_ref.Gce_8h), max(diag_ref.Gce_8h));
fprintf('Two-way sorption Gamma_s       in [%+.3e, %+.3e] kg/(m^3*s)\n', ...
    diag_ref.min_Gs, diag_ref.max_Gs);
fprintf('Gamma_s at t = 4 h             in [%+.3e, %+.3e] kg/(m^3*s)\n', ...
    min(diag_ref.Gs_4h), max(diag_ref.Gs_4h));
fprintf('Gamma_s at t = 8 h             in [%+.3e, %+.3e] kg/(m^3*s)\n', ...
    min(diag_ref.Gs_8h), max(diag_ref.Gs_8h));
fprintf('Exact radial conservation res  = %.2e\n', diag_ref.max_cons_res);
fprintf('Exact latent-heat mismatch     = %.2e W/m^3\n', diag_ref.max_enth_res);
fprintf('Bound water W_f at t = 8 h     in [%.2f%%, %.2f%%] (initial %.2f%%)\n\n', ...
    100*min(diag_ref.Wf_end), 100*max(diag_ref.Wf_end), 100*weq_gab(params.RH_init, params.Wm, params.Cg, params.Kg));

fprintf('Max cell Peclet (M=80)         : Pe_T = %.3e, Pe_Ca = %.3e\n', diag_ref.max_PeT, diag_ref.max_PeCa);

%% 3. Nested-mesh spatial + radial self-convergence (N=1440, dt=20s, t=8h)
% JIT warm-up before timing
run_viscose_solver(10, 10, 20, params, 20);

fprintf('=== Table 5(a): Spatial + Radial Self-Convergence (M = Mr, N = 1440, dt = 20 s, t = 8 h) ===\n');
M_list = [10, 20, 40, 80, 160, 320];
N_sp   = 1440;
nM     = numel(M_list);
sol_sp  = cell(nM, 1);
cpu_sp  = zeros(nM, 1);
step_sp = zeros(nM, 1);

for m = 1:nM
    M_cur = M_list(m);
    t0 = tic;
    [sol_sp{m}.T, sol_sp{m}.Ca, sol_sp{m}.Wt, sol_sp{m}.Cfp, diag_m] = ...
        run_viscose_solver(M_cur, M_cur, N_sp, params, N_sp);
    
    if m == 1
        fprintf('Max cell Peclet (M=%d)         : Pe_T = %.3e, Pe_Ca = %.3e\n', M_cur, diag_m.max_PeT, diag_m.max_PeCa);
    end
    
    t_one = toc(t0);
    if t_one < 0.25
        n_rep = min(15, max(3, ceil(0.25 / max(t_one, 1e-5))));
        t0 = tic;
        for r_i = 1:n_rep
            run_viscose_solver(M_cur, M_cur, N_sp, params, N_sp);
        end
        cpu_sp(m) = toc(t0) / n_rep;
    else
        cpu_sp(m) = t_one;
    end
    step_sp(m) = 1e3 * cpu_sp(m) / N_sp;
end

fprintf('%7s %9s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %8s %8s\n', ...
    'Mc/Mf', 'Fo_v', 'D_T(L2)', 'Ord', 'D_Ca(L2)', 'Ord', 'D_Wt(L2)', 'Ord', ...
    'D_Cfp(xr)', 'Ord', 'D_T(H1)', 'Ord', 'D_Ca(H1)', 'Ord', 'D_Wt(H1)', 'Ord', 'CPU(s)', 'ms/step');
fprintf('%s\n', repmat('-', 1, 170));

prev_err = zeros(1, 7);
dt_sp = params.Te / N_sp;
for m = 1:nM-1
    Mc  = M_list(m); Mf = M_list(m+1);
    dxc = params.L / Mc; dxf = params.L / Mf;
    wrc = radial_weights_vec(Mc, params.Rf);

    Tc  = sol_sp{m}.T(:, end);    Tf = sol_sp{m+1}.T(1:2:end, end);
    Cc  = sol_sp{m}.Ca(:, end);   Cf = sol_sp{m+1}.Ca(1:2:end, end);
    Wc  = sol_sp{m}.Wt(:, end);   Wf = sol_sp{m+1}.Wt(1:2:end, end);
    Fc  = sol_sp{m}.Cfp(:,:,end); Ff = sol_sp{m+1}.Cfp(1:2:end, 1:2:end, end);

    dT_L2  = norm_L2_x(Tf - Tc, dxc);
    dCa_L2 = norm_L2_x(Cf - Cc, dxc);
    dWt_L2 = norm_L2_x(Wf - Wc, dxc);
    dCfp   = norm_L2_xr(Ff - Fc, dxc, wrc);
    dT_H1  = norm_H1_x(Tf - Tc, dxc);
    dCa_H1 = norm_H1_x(Cf - Cc, dxc);
    dWt_H1 = norm_H1_x(Wf - Wc, dxc);
    cur_err = [dT_L2, dCa_L2, dWt_L2, dCfp, dT_H1, dCa_H1, dWt_H1];
    Fo_v    = (params.Da / params.tau) * dt_sp / (dxf^2);

    if m == 1
        fprintf('%3d/%3d %9.2e | %10.3e    -- | %10.3e    -- | %10.3e    -- | %10.3e    -- | %10.3e    -- | %10.3e    -- | %10.3e    -- | %8.4f %8.4f\n', ...
            Mc, Mf, Fo_v, dT_L2, dCa_L2, dWt_L2, dCfp, dT_H1, dCa_H1, dWt_H1, cpu_sp(m+1), step_sp(m+1));
    else
        ord = log2(prev_err ./ cur_err);
        fprintf('%3d/%3d %9.2e | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %8.4f %8.4f\n', ...
            Mc, Mf, Fo_v, dT_L2, ord(1), dCa_L2, ord(2), dWt_L2, ord(3), dCfp, ord(4), dT_H1, ord(5), dCa_H1, ord(6), dWt_H1, ord(7), cpu_sp(m+1), step_sp(m+1));
    end
    prev_err = cur_err;
end

%% 4. Nested-mesh temporal self-convergence (M=Mr=40, terminal time t = 8h)
fprintf('\n=== Table 5(b): Temporal Self-Convergence (M = Mr = 40, t = 8 h) ===\n');
N_list = [360, 720, 1440, 2880, 5760]; % dt = 80, 40, 20, 10, 5 s
M_tm   = 40;
dxc    = params.L / M_tm;
wrc    = radial_weights_vec(M_tm, params.Rf);

nN     = numel(N_list);
sol_tm  = cell(nN, 1);
cpu_tm  = zeros(nN, 1);
step_tm = zeros(nN, 1);

for m = 1:nN
    N_cur = N_list(m);
    t0 = tic;
    [sol_tm{m}.T, sol_tm{m}.Ca, sol_tm{m}.Wt, sol_tm{m}.Cfp] = ...
        run_viscose_solver(M_tm, M_tm, N_cur, params, N_cur);
    t_one = toc(t0);
    if t_one < 0.25
        n_rep = min(15, max(3, ceil(0.25 / max(t_one, 1e-5))));
        t0 = tic;
        for r_i = 1:n_rep
            run_viscose_solver(M_tm, M_tm, N_cur, params, N_cur);
        end
        cpu_tm(m) = toc(t0) / n_rep;
    else
        cpu_tm(m) = t_one;
    end
    step_tm(m) = 1e3 * cpu_tm(m) / N_cur;
end

fprintf('%9s %9s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %8s %8s\n', ...
    'Nc/Nf', 'Fo_v', 'D_T(L2)', 'Ord', 'D_Ca(L2)', 'Ord', 'D_Wt(L2)', 'Ord', ...
    'D_Cfp(xr)', 'Ord', 'D_T(H1)', 'Ord', 'D_Ca(H1)', 'Ord', 'D_Wt(H1)', 'Ord', 'CPU(s)', 'ms/step');
fprintf('%s\n', repmat('-', 1, 172));

prev_err = zeros(1, 7);
for m = 1:nN-1
    Nc   = N_list(m); Nf = N_list(m+1);
    dtf  = params.Te / Nf;
    Fo_v = (params.Da / params.tau) * dtf / (dxc^2);

    dT_L2  = norm_L2_x(sol_tm{m+1}.T(:,end)       - sol_tm{m}.T(:,end),       dxc);
    dCa_L2 = norm_L2_x(sol_tm{m+1}.Ca(:,end)      - sol_tm{m}.Ca(:,end),      dxc);
    dWt_L2 = norm_L2_x(sol_tm{m+1}.Wt(:,end)      - sol_tm{m}.Wt(:,end),      dxc);
    dCfp   = norm_L2_xr(sol_tm{m+1}.Cfp(:,:,end)  - sol_tm{m}.Cfp(:,:,end),   dxc, wrc);
    dT_H1  = norm_H1_x(sol_tm{m+1}.T(:,end)       - sol_tm{m}.T(:,end),       dxc);
    dCa_H1 = norm_H1_x(sol_tm{m+1}.Ca(:,end)      - sol_tm{m}.Ca(:,end),      dxc);
    dWt_H1 = norm_H1_x(sol_tm{m+1}.Wt(:,end)      - sol_tm{m}.Wt(:,end),      dxc);
    cur_err = [dT_L2, dCa_L2, dWt_L2, dCfp, dT_H1, dCa_H1, dWt_H1];

    if m == 1
        fprintf('%4d/%4d %9.2e | %10.3e    -- | %10.3e    -- | %10.3e    -- | %10.3e    -- | %10.3e    -- | %10.3e    -- | %10.3e    -- | %8.4f %8.4f\n', ...
            Nc, Nf, Fo_v, dT_L2, dCa_L2, dWt_L2, dCfp, dT_H1, dCa_H1, dWt_H1, cpu_tm(m+1), step_tm(m+1));
    else
        ord = log2(prev_err ./ cur_err);
        fprintf('%4d/%4d %9.2e | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %8.4f %8.4f\n', ...
            Nc, Nf, Fo_v, dT_L2, ord(1), dCa_L2, ord(2), dWt_L2, ord(3), dCfp, ord(4), dT_H1, ord(5), dCa_H1, ord(6), dWt_H1, ord(7), cpu_tm(m+1), step_tm(m+1));
    end
    prev_err = cur_err;
end

%% 4b. Optional dry-to-wet condensation front check (outside Theorem 1 wet regime)
if run_dry_front_check
    fprintf('\n=== Optional Dry-to-Wet Front Check (M = Mr = 80, W_tilde_init = 0) ===\n');
    params_dry = params;
    params_dry.Wt0_val = 0.0;
    for N_dw = [720, 1440, 2880]
        [~, ~, Wt_dw, ~, diag_dw] = run_viscose_solver(80, 80, N_dw, params_dry, N_dw);
        wet_pct = 100.0 * mean(Wt_dw(:, end) > 1e-12);
        fprintf('N=%4d | W_end_max=%.5f | wet_zone=%.1f%% | RH_max=%.2f%% | min_W_raw=%.3e | r_cons=%.2e\n', ...
            N_dw, max(Wt_dw(:, end)), wet_pct, 100*diag_dw.max_RH, diag_dw.min_Wt_raw, diag_dw.max_cons_res);
    end
end

%% 5. Publication-ready 2x2 figure (figs/Fig_Viscose_NonNorm_Coupled.{pdf,png})
x_cm = linspace(0, params.L * 100, 81)';   % [cm]
r_um = linspace(0, params.Rf * 1e6, 81)';  % [um]

c_blue  = [0.00, 0.45, 0.74];
c_red   = [0.85, 0.33, 0.10];
c_gold  = [0.93, 0.69, 0.13];
c_green = [0.20, 0.55, 0.18];
c_gray  = [0.45, 0.45, 0.45];

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1, 1, 9.2, 6.8]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- Panel (a): Temperature and Relative Humidity at t = 8 h ---
nexttile;
T_end_C = T_ref(:, end) - 273.16;  % triple-point offset matching P_sat(T)
[Ps_end, ~] = psat_func(T_ref(:, end));
RH_end_pct = 100.0 * (params.Rv * Ca_ref(:, end) .* T_ref(:, end) ./ Ps_end);

yyaxis left;
plot(x_cm, T_end_C, '-', 'LineWidth', 1.8, 'Color', c_blue);
ylabel('Temperature $T\ (^\circ\mathrm{C})$', 'Interpreter', 'latex');
ylim([5, 38]);

yyaxis right;
plot(x_cm, RH_end_pct, '--', 'LineWidth', 1.8, 'Color', c_red); hold on;
yline(100, ':', 'Color', [0.35, 0.35, 0.35], 'LineWidth', 1.2);
ylabel('Relative humidity $RH\ (\%)$', 'Interpreter', 'latex');
ylim([92, 102]);

xlabel('$x\ (\mathrm{cm})$', 'Interpreter', 'latex');
title('(a) Temperature and $RH$ at $t = 8\,\mathrm{h}$', 'Interpreter', 'latex');
legend({'$T(x,8\,\mathrm{h})$', '$RH(x,8\,\mathrm{h})$', '$RH=100\%$'}, ...
    'Interpreter', 'latex', 'Location', 'southwest', 'Box', 'off');
grid on; set(gca, 'FontName', 'Times New Roman', 'FontSize', 10);

% --- Panel (b): Free liquid water evolution ---
nexttile;
colors = [c_gray; c_blue; c_gold; c_red];
styles = {':', '-.', '--', '-'};
hold on;
for s = 1:numel(snap_hours)
    plot(x_cm, Wt_ref(:, s), styles{s}, 'LineWidth', 1.7, 'Color', colors(s, :));
end
hold off;
xlabel('$x\ (\mathrm{cm})$', 'Interpreter', 'latex');
ylabel('Free liquid water $\tilde{W}$', 'Interpreter', 'latex');
title('(b) Free liquid water evolution', 'Interpreter', 'latex');
legend({'$t = 0\,\mathrm{h}$', '$t = 2\,\mathrm{h}$', '$t = 4\,\mathrm{h}$', '$t = 8\,\mathrm{h}$'}, ...
    'Interpreter', 'latex', 'Location', 'south', 'NumColumns', 2, 'Box', 'off');
ylim([0.075, 0.168]);
grid on; set(gca, 'FontName', 'Times New Roman', 'FontSize', 10);

% --- Panel (c): Bidirectional phase-change Gamma_ce & two-way sorption/desorption Gamma_s ---
ax_c = nexttile;
yyaxis left;
plot(x_cm, diag_ref.Gce_8h * 1e3, '-', 'LineWidth', 1.8, 'Color', c_blue); hold on;
yline(0, ':', 'Color', [0.35, 0.35, 0.35], 'LineWidth', 1.2);
ylabel('$\Gamma_{ce}\ (10^{-3}\,\mathrm{kg\,m^{-3}\,s^{-1}})$', 'Interpreter', 'latex');
ylim([-6.2, 1.2]);

yyaxis right;
plot(x_cm, diag_ref.Gs_4h * 1e5, '--', 'LineWidth', 1.7, 'Color', c_green); hold on;
plot(x_cm, diag_ref.Gs_8h * 1e5, '-.', 'LineWidth', 1.7, 'Color', c_red);
ylabel('$\Gamma_s\ (10^{-5}\,\mathrm{kg\,m^{-3}\,s^{-1}})$', 'Interpreter', 'latex');
ylim([-5.5, 5.5]);
ax_c.YAxis(2).Color = c_green;

xlabel('$x\ (\mathrm{cm})$', 'Interpreter', 'latex');
title('(c) Phase change $\Gamma_{ce}$ and two-way $\Gamma_s$', 'Interpreter', 'latex');
legend({'$\Gamma_{ce}(x,8\,\mathrm{h})$', 'Zero line', '$\Gamma_s(x,4\,\mathrm{h})$', '$\Gamma_s(x,8\,\mathrm{h})$'}, ...
    'Interpreter', 'latex', 'Location', 'south', 'NumColumns', 2, 'Box', 'off');
grid on; set(gca, 'FontName', 'Times New Roman', 'FontSize', 10);

% --- Panel (d): Spatially varying radial bound-water profiles C_f'(x,r,8h)/rho (%) ---
nexttile;
Wf_init_pct = 100.0 * weq_gab(params.RH_init, params.Wm, params.Cg, params.Kg);
Cfp_end_pct = 100.0 * Cfp_ref(:, :, end) / params.rho;
hold on;
yline(Wf_init_pct, ':', 'Color', c_gray, 'LineWidth', 1.5);
plot(r_um, Cfp_end_pct(1,  :), '--', 'LineWidth', 1.7, 'Color', c_gold);
plot(r_um, Cfp_end_pct(41, :), '-',  'LineWidth', 1.8, 'Color', c_blue);
plot(r_um, Cfp_end_pct(81, :), '-.', 'LineWidth', 1.8, 'Color', c_red);
hold off;
xlabel('$r\ (\mu\mathrm{m})$', 'Interpreter', 'latex');
ylabel('Intra-fiber moisture $C_f^{\prime}/\rho\ (\%)$', 'Interpreter', 'latex');
title('(d) Radial profiles at $t = 8\,\mathrm{h}$ (sorption vs.\ desorption)', 'Interpreter', 'latex');
legend({'Initial ($t=0\,\mathrm{h}$)', '$x = 0$ (inner)', '$x = L/2$ (sorption)', '$x = L$ (desorption)'}, ...
    'Interpreter', 'latex', 'Location', 'northwest', 'Box', 'off');
xlim([0, params.Rf * 1e6]);
ylim([20.0, 29.5]);
grid on; set(gca, 'FontName', 'Times New Roman', 'FontSize', 10);

out_pdf = fullfile('figs', 'Fig_Viscose_NonNorm_Coupled.pdf');
out_png = fullfile('figs', 'Fig_Viscose_NonNorm_Coupled.png');
exportgraphics(fig, out_pdf, 'ContentType', 'vector');
exportgraphics(fig, out_png, 'Resolution', 600);
fprintf('\nSaved figure to %s\n', out_pdf);
end

%% ========================================================================
% Local Functions
% =========================================================================
function [T_s, Ca_s, Wt_s, Cfp_s, diag] = run_viscose_solver(M, Mr, N, p, save_steps)
    dx = p.L  / M;
    dr = p.Rf / Mr;
    dt = p.Te / N;

    x  = linspace(0, p.L,  M + 1)';
    wr = radial_weights_vec(Mr, p.Rf);
    r_lh = (Mr - 0.5) * dr;

    % Constant radial M-matrix A_r and static-condensation basis phi
    ar = zeros(Mr, 1); br = zeros(Mr, 1); cr = zeros(Mr, 1);
    br(1) = 1.0 + 4.0*p.df*dt / dr^2;
    cr(1) = -4.0*p.df*dt / dr^2;
    for q = 2:Mr
        rq = (q - 1) * dr;
        rm = (q - 1.5) * dr;
        rp = (q - 0.5) * dr;
        ar(q) = -p.df*dt*rm / (rq*dr^2);
        br(q) = 1.0 + p.df*dt*(rm + rp) / (rq*dr^2);
        if q < Mr
            cr(q) = -p.df*dt*rp / (rq*dr^2);
        end
    end
    Ar  = spdiags([[ar(2:end); 0], br, [0; cr(1:end-1)]], [-1, 0, 1], Mr, Mr);
    dAr = decomposition(Ar, 'banded');
    rhs_phi = zeros(Mr, 1); rhs_phi(Mr) = p.df*dt*r_lh / (((Mr - 1)*dr) * dr^2);
    phi_int = dAr \ rhs_phi;
    kappa_r = (2.0 / p.Rf^2) * (p.df*r_lh*(1.0 - phi_int(Mr))/dr + wr(Mr+1)/dt);

    [Ps_in,  ~] = psat_func(p.Tin);
    [Ps_env, ~] = psat_func(p.Tenv);
    Cae = p.RHenv * Ps_env / (p.Rv * p.Tenv);

    % Smooth compatible initial conditions
    T = p.Tin + (p.Tenv - p.Tin) * (x / p.L);
    [Ps_init, ~] = psat_func(T);
    Ca  = p.RH_init * Ps_init ./ (p.Rv * T);
    Wt  = p.Wt0_val * ones(M + 1, 1);
    Cfp = repmat(p.rho * weq_gab(p.RH_init, p.Wm, p.Cg, p.Kg), M + 1, Mr + 1);

    ce_pref    = (2.0 * p.E / p.Rf) * sqrt(p.Mol / (2.0 * pi * p.R_univ));
    Rt_out     = p.Rt1 + 1.0 / p.ht;
    Rd_out     = p.Rd1 + 1.0 / p.hc;
    phi_s      = 1.0 - p.eps0;         % constant dry-fiber volume fraction
    rho_dry    = p.rho * phi_s;        % constant dry-fiber mass density rho*(1-eps0)

    nSave = numel(save_steps);
    T_s   = zeros(M + 1, nSave);
    Ca_s  = zeros(M + 1, nSave);
    Wt_s  = zeros(M + 1, nSave);
    Cfp_s = zeros(M + 1, Mr + 1, nSave);

    save_ptr = 1;
    if save_steps(save_ptr) == 0
        T_s(:, 1) = T; Ca_s(:, 1) = Ca; Wt_s(:, 1) = Wt; Cfp_s(:, :, 1) = Cfp;
        save_ptr = save_ptr + 1;
    end

    diag.min_Wt  = min(Wt);  diag.max_Wt  = max(Wt);
    diag.min_RH  = inf;      diag.max_RH  = -inf;
    diag.min_Gce = inf;      diag.max_Gce = -inf;
    diag.min_Gs  = inf;      diag.max_Gs  = -inf;
    diag.max_cons_res = 0.0;
    diag.max_enth_res = 0.0;
    diag.min_Wt_raw = 0.0;

    diag.max_PeT  = 0.0;
    diag.max_PeCa = 0.0;

    diag.Gs_4h   = zeros(M+1, 1);
    diag.Gs_8h   = zeros(M+1, 1);
    diag.Gce_8h  = zeros(M+1, 1);

    idx  = (2:M)';
    dTT  = zeros(M+1, 1); dCC  = zeros(M+1, 1);
    subT = zeros(M, 1);   supT = zeros(M, 1);
    subC = zeros(M, 1);   supC = zeros(M, 1);
    rhsT = zeros(M+1, 1); rhsC = zeros(M+1, 1);
    aW   = zeros(M+1, 1); bW   = zeros(M+1, 1); cW = zeros(M+1, 1); rhsW = zeros(M+1, 1);

    k_4h = round(N / 2);

    for k = 1:N
        tk1  = k * dt;
        RHin = p.RHin_hi - p.RH_drop * 0.5 * (1.0 + tanh((tk1 - 4.0*3600.0) / 1800.0));
        Ca0  = RHin * Ps_in / (p.Rv * p.Tin);

        Cf_avg = (2.0 / p.Rf^2) * (Cfp * wr);
        eps_k  = p.eps0 - (p.rho / p.rhow) * Wt * phi_s;

        [Psat, dPsat] = psat_func(T);
        Pv = p.Rv * Ca .* T;
        RH = Pv ./ Psat;
        [Weq, dWeq] = weq_gab(RH, p.Wm, p.Cg, p.Kg);
        g_k      = p.rho * Weq;
        alpha_Ca = p.rho * dWeq .* (p.Rv * T ./ Psat);
        alpha_T  = p.rho * dWeq .* RH .* (dPsat./Psat - 1.0./T);

        Wtot = Wt + Cf_avg / p.rho;
        fac  = 1.0 + (p.rho / p.rhow) * Wtot;
        Cv   = eps_k * p.Cva + (1.0 - eps_k) .* (p.Cvf + (p.rho / p.rhow) * Wtot * p.Cvw) ./ fac;
        Ke   = eps_k * p.kg  + (1.0 - eps_k) .* (p.kf  + (p.rho / p.rhow) * Wtot * p.kw)  ./ fac;
        D    = (p.Da / p.tau) * eps_k;
        Dw   = rho_dry * (p.dl_coeff * (max(Wt, 0.0).^(1.0/3.0)));

        epsh = 0.5 * (eps_k(1:M) + eps_k(2:M+1));
        uh   = -p.Kx_mu * diff(Pv) / dx;
        Ah   = -epsh .* uh * p.Cva;
        Bh   = -epsh .* uh;
        Kh   = 0.5 * (Ke(1:M) + Ke(2:M+1));
        Dh   = 0.5 * (D(1:M)  + D(2:M+1));
        Dwh  = 0.5 * (Dw(1:M) + Dw(2:M+1));

        diag.max_PeT  = max(diag.max_PeT,  max(abs(Ah) * dx ./ Kh));
        diag.max_PeCa = max(diag.max_PeCa, max(abs(Bh) * dx ./ Dh));

        % Unified full tangent linearization of Gamma_ce in (T, Ca) with dry-state cutoff
        active   = (RH >= 1.0) | (Wt > 1e-14);
        beta_ce  = zeros(M+1, 1); H_ce = zeros(M+1, 1);
        Gamma_ce = zeros(M+1, 1); dGce_dT = zeros(M+1, 1); ce0 = zeros(M+1, 1);
        if any(active)
            beta_ce(active)  = ce_pref * sqrt((1.0 - p.eps0) * (1.0 - eps_k(active)));
            H_ce(active)     = beta_ce(active) * p.Rv .* sqrt(T(active));
            G_ce_act         = beta_ce(active) .* Psat(active) ./ sqrt(T(active));
            Gamma_ce(active) = H_ce(active) .* Ca(active) - G_ce_act;
            dGce_dT(active)  = beta_ce(active) .* ((p.Rv*Ca(active) + Psat(active)./T(active)) ./ (2.0*sqrt(T(active))) - dPsat(active) ./ sqrt(T(active)));
            ce0(active)      = Gamma_ce(active) - dGce_dT(active).*T(active) - H_ce(active).*Ca(active);
        end

        % Static condensation of radial sub-problem
        Cfp_ring = (dAr \ Cfp(:, 1:Mr)')';
        beta_r   = (2.0 / p.Rf^2) * (p.df*r_lh*Cfp_ring(:, Mr)/dr + wr(Mr+1)*Cfp(:, Mr+1)/dt);
        q0       = kappa_r*(g_k - alpha_Ca.*Ca + alpha_T.*T) - beta_r;
        s_Ca     = phi_s * (kappa_r * alpha_Ca);
        s_T      = phi_s * (kappa_r * alpha_T);
        s0       = phi_s * q0;

        dTC = -p.lam * (s_Ca + H_ce);
        dCT = dGce_dT - s_T;

        dTT(1)  = Cv(1)/dt + Ah(1)/dx + (2.0/dx)*(Kh(1)/dx + 1.0/p.Rt0) - p.lam*dGce_dT(1) + p.lam*s_T(1);
        supT(1) = -Ah(1)/dx - (2.0/dx)*(Kh(1)/dx);
        rhsT(1) = (Cv(1)/dt)*T(1) + (2.0/dx)*(p.Tin/p.Rt0) + p.lam*(ce0(1) + s0(1));

        dCC(1)  = eps_k(1)/dt + Bh(1)/dx + (2.0/dx)*(D(1)/dx + 1.0/p.Rd0) + H_ce(1) + s_Ca(1);
        supC(1) = -Bh(1)/dx - (2.0/dx)*(D(1)/dx);
        rhsC(1) = (eps_k(1)/dt)*Ca(1) + (2.0/dx)*(Ca0/p.Rd0) - ce0(1) - s0(1);

        Dbar        = 0.5 * (Dh(idx) + Dh(idx-1));
        subT(idx-1) = Ah(idx-1)/(2.0*dx) - Kh(idx-1)/dx^2;
        dTT(idx)    = Cv(idx)/dt + (Ah(idx) - Ah(idx-1))/(2.0*dx) + (Kh(idx) + Kh(idx-1))/dx^2 - p.lam*dGce_dT(idx) + p.lam*s_T(idx);
        supT(idx)   = -Ah(idx)/(2.0*dx) - Kh(idx)/dx^2;
        rhsT(idx)   = (Cv(idx)/dt).*T(idx) + p.lam*(ce0(idx) + s0(idx));

        subC(idx-1) = Bh(idx-1)/(2.0*dx) - Dbar/dx^2;
        dCC(idx)    = eps_k(idx)/dt + (Bh(idx) - Bh(idx-1))/(2.0*dx) + 2.0*Dbar/dx^2 + H_ce(idx) + s_Ca(idx);
        supC(idx)   = -Bh(idx)/(2.0*dx) - Dbar/dx^2;
        rhsC(idx)   = (eps_k(idx)/dt).*Ca(idx) - ce0(idx) - s0(idx);

        subT(M)   = Ah(M)/dx - (2.0/dx)*(Kh(M)/dx);
        dTT(M+1)  = Cv(M+1)/dt - Ah(M)/dx + (2.0/dx)*(Kh(M)/dx + 1.0/Rt_out) - p.lam*dGce_dT(M+1) + p.lam*s_T(M+1);
        rhsT(M+1) = (Cv(M+1)/dt)*T(M+1) + (2.0/dx)*(p.Tenv/Rt_out) + p.lam*(ce0(M+1) + s0(M+1));

        subC(M)   = Bh(M)/dx - (2.0/dx)*(D(M+1)/dx);
        dCC(M+1)  = eps_k(M+1)/dt - Bh(M)/dx + (2.0/dx)*(D(M+1)/dx + 1.0/Rd_out) + H_ce(M+1) + s_Ca(M+1);
        rhsC(M+1) = (eps_k(M+1)/dt)*Ca(M+1) + (2.0/dx)*(Cae/Rd_out) - ce0(M+1) - s0(M+1);

        [T_new, Ca_new] = solve_block_tridiag2(subT, dTT, supT, dTC, dCT, subC, dCC, supC, rhsT, rhsC);

        % Recover radial field and conservative flux
        Cfp_b_new  = g_k + alpha_Ca.*(Ca_new - Ca) - alpha_T.*(T_new - T);
        Cfp_new    = [Cfp_ring + Cfp_b_new * phi_int', Cfp_b_new];
        q_hat      = (2.0 / p.Rf^2) * (p.df*r_lh*(Cfp_new(:, Mr+1) - Cfp_new(:, Mr))/dr ...
                     + wr(Mr+1)*(Cfp_new(:, Mr+1) - Cfp(:, Mr+1))/dt);
        Gs_new     = phi_s * q_hat;
        Cf_avg_new = (2.0 / p.Rf^2) * (Cfp_new * wr);

        % Unified full tangent phase-change rate & sequential free-water solve
        Gamma_ce_new = ce0 + dGce_dT.*T_new + H_ce.*Ca_new;
        Gamma_ce_inc = Gamma_ce + dGce_dT.*(T_new - T) + H_ce.*(Ca_new - Ca);

        bW(1)   = rho_dry/dt + (2.0/dx)*(Dwh(1)/dx);
        cW(1)   = -(2.0/dx)*(Dwh(1)/dx);
        rhsW(1) = (rho_dry/dt)*Wt(1) + Gamma_ce_new(1);

        Dwbar     = 0.5 * (Dwh(idx) + Dwh(idx-1));
        aW(idx)   = -Dwbar/dx^2;
        bW(idx)   = rho_dry/dt + 2.0*Dwbar/dx^2;
        cW(idx)   = -Dwbar/dx^2;
        rhsW(idx) = (rho_dry/dt)*Wt(idx) + Gamma_ce_new(idx);

        aW(M+1)   = -(2.0/dx)*(Dwh(M)/dx);
        bW(M+1)   = rho_dry/dt + (2.0/dx)*(Dwh(M)/dx);
        rhsW(M+1) = (rho_dry/dt)*Wt(M+1) + Gamma_ce_new(M+1);
        Wt_raw          = solve_tridiag(aW, bW, cW, rhsW);
        diag.min_Wt_raw = min(diag.min_Wt_raw, min(Wt_raw));
        Wt_new          = max(Wt_raw, 0.0);

        % Update diagnostics
        diag.min_Wt  = min(diag.min_Wt,  min(Wt_new));
        diag.max_Wt  = max(diag.max_Wt,  max(Wt_new));
        diag.min_RH  = min(diag.min_RH,  min(RH));
        diag.max_RH  = max(diag.max_RH,  max(RH));
        diag.min_Gce = min(diag.min_Gce, min(Gamma_ce_new));
        diag.max_Gce = max(diag.max_Gce, max(Gamma_ce_new));
        diag.min_Gs  = min(diag.min_Gs,  min(Gs_new));
        diag.max_Gs  = max(diag.max_Gs,  max(Gs_new));
        diag.max_cons_res = max(diag.max_cons_res, max(abs(q_hat - (Cf_avg_new - Cf_avg)/dt)));
        diag.max_enth_res = max(diag.max_enth_res, max(abs(p.lam * (Gamma_ce_inc - Gamma_ce_new))));
        if k == k_4h, diag.Gs_4h = Gs_new; end
        if k == N,    diag.Gs_8h = Gs_new; diag.Gce_8h = Gamma_ce_new; end

        T = T_new; Ca = Ca_new; Wt = Wt_new; Cfp = Cfp_new;

        if save_ptr <= nSave && k == save_steps(save_ptr)
            T_s(:, save_ptr)      = T;
            Ca_s(:, save_ptr)     = Ca;
            Wt_s(:, save_ptr)     = Wt;
            Cfp_s(:, :, save_ptr) = Cfp;
            save_ptr = save_ptr + 1;
        end
    end

    diag.Wf_end = (2.0 / p.Rf^2) * (Cfp * wr) / p.rho;
end

function wr = radial_weights_vec(Mr, Rf)
    dr    = Rf / Mr;
    r_col = linspace(0, Rf, Mr + 1)';
    wr    = zeros(Mr + 1, 1);
    wr(1)    = dr^2 / 8.0;
    wr(2:Mr) = r_col(2:Mr) * dr;
    r_lh     = (Mr - 0.5) * dr;
    wr(Mr+1) = 0.5 * (Rf^2 - r_lh^2);
end

function [P, dP] = psat_func(T)
    ex = exp(0.052227 * (T - 273.16));
    P  = 966.2072 * ex - 398.0646;
    dP = 966.2072 * 0.052227 * ex;
end

function [W, dW] = weq_gab(RH, Wm, Cg, Kg)
    u1 = 1.0 - Kg .* RH;
    u2 = 1.0 + (Cg - 1.0) * Kg .* RH;
    W  = (Wm * Cg * Kg .* RH) ./ (u1 .* u2);
    dW = (Wm * Cg * Kg .* (1.0 + (Cg - 1.0)*(Kg .* RH).^2)) ./ ((u1 .* u2).^2);
end

function [T, Ca] = solve_block_tridiag2(subT, dTT, supT, dTC, dCT, subC, dCC, supC, rhsT, rhsC)
    n   = numel(dTT);
    u11 = zeros(n, 1); u12 = zeros(n, 1); u21 = zeros(n, 1); u22 = zeros(n, 1);
    y1  = zeros(n, 1); y2  = zeros(n, 1);

    m11 = dTT(1); m12 = dTC(1); m21 = dCT(1); m22 = dCC(1);
    invdet = 1.0 / (m11*m22 - m12*m21);
    i11 =  m22*invdet; i12 = -m12*invdet;
    i21 = -m21*invdet; i22 =  m11*invdet;
    u11(1) = i11*supT(1); u12(1) = i12*supC(1);
    u21(1) = i21*supT(1); u22(1) = i22*supC(1);
    y1(1)  = i11*rhsT(1) + i12*rhsC(1);
    y2(1)  = i21*rhsT(1) + i22*rhsC(1);

    for i = 2:n
        aT  = subT(i-1); aC = subC(i-1);
        m11 = dTT(i) - aT*u11(i-1);
        m12 = dTC(i) - aT*u12(i-1);
        m21 = dCT(i) - aC*u21(i-1);
        m22 = dCC(i) - aC*u22(i-1);
        invdet = 1.0 / (m11*m22 - m12*m21);
        i11 =  m22*invdet; i12 = -m12*invdet;
        i21 = -m21*invdet; i22 =  m11*invdet;
        r1 = rhsT(i) - aT*y1(i-1);
        r2 = rhsC(i) - aC*y2(i-1);
        y1(i) = i11*r1 + i12*r2;
        y2(i) = i21*r1 + i22*r2;
        if i < n
            u11(i) = i11*supT(i); u12(i) = i12*supC(i);
            u21(i) = i21*supT(i); u22(i) = i22*supC(i);
        end
    end

    T = zeros(n, 1); Ca = zeros(n, 1);
    T(n) = y1(n); Ca(n) = y2(n);
    for i = n-1:-1:1
        T(i)  = y1(i) - (u11(i)*T(i+1) + u12(i)*Ca(i+1));
        Ca(i) = y2(i) - (u21(i)*T(i+1) + u22(i)*Ca(i+1));
    end
end

function x = solve_tridiag(a, b, c, d)
    n   = numel(d);
    c_p = zeros(n, 1);
    d_p = zeros(n, 1);
    c_p(1) = c(1) / b(1);
    d_p(1) = d(1) / b(1);
    for i = 2:n
        denom  = b(i) - a(i) * c_p(i-1);
        c_p(i) = c(i) / denom;
        d_p(i) = (d(i) - a(i) * d_p(i-1)) / denom;
    end
    x    = zeros(n, 1);
    x(n) = d_p(n);
    for i = n-1:-1:1
        x(i) = d_p(i) - c_p(i) * x(i+1);
    end
end

function val = norm_L2_x(v, dx)
    val = sqrt(dx * (0.5*v(1)^2 + sum(v(2:end-1).^2) + 0.5*v(end)^2));
end

function val = norm_H1_x(v, dx)
    val = sqrt(dx*(0.5*v(1)^2 + sum(v(2:end-1).^2) + 0.5*v(end)^2) + dx*sum((diff(v)/dx).^2));
end

function val = norm_L2_xr(Y, dx, wr)
    r2  = (Y.^2) * wr;
    val = sqrt(dx * (0.5*r2(1) + sum(r2(2:end-1)) + 0.5*r2(end)));
end