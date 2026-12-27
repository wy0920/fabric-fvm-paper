function Example1_MMS()
% =========================================================================
% Example 1: Method of Manufactured Solutions (MMS) Convergence Test
%
% Reproduces Tables 3 and 4 and Figures 1 and 2 of:
%   "A Linearly Implicit Finite Volume Scheme with Convergence Analysis for
%    Coupled Heat and Moisture Transfer in Fabrics"
%
% Scheme features verified (Section 3 & Theorem 1):
%   - Constant dry-fiber fraction (1 - eps0) in liquid storage/diffusion
%     and fiber sorption source; variable porosity eps in gas/property laws;
%   - Tangent surface linearization, conservative radial half-cell flux,
%     and analytical static condensation (O(M*Mr) cost per time step);
%   - Unified full-tangent phase-change linearization across (T, Ca, W_tilde).
%
% Outputs:
%   - Table 3(a)-(b): Simultaneous refinement (M = Mr, N = M^2/4, dt = 4*dx^2)
%   - Table 3(c):     Independent radial refinement (Te = 0.05, M = 640, N = 20000)
%   - Table 3(d):     Independent spatial refinement at fixed dt = 0.05
%   - Table 4(a)-(b): Temporal refinement on fixed mesh (M = Mr = 200)
%   - Figures saved to:
%       figs/Fig_MMS_NonNorm_Convergence.{pdf,png}
%       figs/Fig_MMS_NonNorm_ErrorBehavior.{pdf,png}
% =========================================================================

if ~exist('figs', 'dir')
    mkdir('figs');
end

% Dimensionless O(1) model parameters satisfying (H1)-(H3)
prm.L       = 1.0;
prm.Rf      = 1.0;
prm.Te      = 1.0;

prm.eps0    = 0.8;
prm.rho     = 1.2;
prm.rhow    = 1.0;
prm.Cva     = 1.0;
prm.Cvf     = 1.5;
prm.Cvw     = 2.0;
prm.kg      = 0.2;
prm.kf      = 0.5;
prm.kw      = 0.8;
prm.Da      = 0.6;
prm.tau     = 1.2;
prm.df      = 0.25;    % Strong radial diffusion to exhibit O(dr^2) cross-scale coupling
prm.c_dl    = 0.2;     % d_l(W_tilde) = c_dl * W_tilde^(1/3)
prm.Rv      = 0.5;
prm.Kx_mu   = 0.5;     % Darcy permeability-to-viscosity ratio Kx/mu
prm.gam0    = 0.8;     % (2*E/Rf) * sqrt(Mol / (2*pi*R))

% Robin boundary parameters
prm.Rt0     = 0.5;
prm.Rt1     = 0.4;
prm.ht      = 2.0;
prm.Rd0     = 0.5;
prm.Rd1     = 0.4;
prm.hc      = 2.0;

% Smooth GAB isotherm parameters for W_eq(RH)
prm.Wm      = 0.25;
prm.Cgab    = 5.0;
prm.Kgab    = 0.7;

% Radial oscillation amplitude (C_f' > 0 everywhere; Gamma_s changes sign)
prm.h_amp   = 0.15;
prm.z0      = fzero(@(z) besselj(0, z), 2.4048);
prm.J1_z0   = besselj(1, prm.z0);

% JIT warm-up before timing
run_mms_solver(10, 10, 25, prm);

%% =================== Table 3(a)-(b): Simultaneous Refinement ============
fprintf('=====================================================================================================================================\n');
fprintf('Table 3(a)-(b): Simultaneous refinement (M = Mr, N = M^2/4, dt = 4*dx^2 = 4*dr^2) [Unified Full Tangent Gamma_ce]\n');
fprintf('=====================================================================================================================================\n');

M_list  = [10, 20, 40, 80, 160, 320];
nM      = numel(M_list);
err1    = zeros(nM, 12); % [T_L2, T_H1, T_Inf, Ca_L2, Ca_H1, Ca_Inf, W_L2, W_H1, W_Inf, eta_xr, deta_xr, q_L2t]
cpu1    = zeros(nM, 1);
step1   = zeros(nM, 1);
cons1   = zeros(nM, 1);
drift1  = zeros(nM, 1);
enth1   = zeros(nM, 1);

peT1    = zeros(nM, 1);
peCa1   = zeros(nM, 1);

for idx = 1:nM
    M  = M_list(idx);
    Mr = M;
    N  = (M * M) / 4;

    t0 = tic;
    [err1(idx, :), cons1(idx), drift1(idx), enth1(idx), diag_tmp] = run_mms_solver(M, Mr, N, prm);

    peT1(idx)  = diag_tmp.max_PeT;
    peCa1(idx) = diag_tmp.max_PeCa;

    t_one = toc(t0);
    if t_one < 0.2
        n_rep = min(40, max(5, ceil(0.2 / max(t_one, 1e-5))));
        t0 = tic;
        for r_i = 1:n_rep
            run_mms_solver(M, Mr, N, prm);
        end
        cpu1(idx) = toc(t0) / n_rep;
    else
        cpu1(idx) = t_one;
    end
    step1(idx) = 1e3 * cpu1(idx) / N;

    if M == 40
        diag_mid = diag_tmp;
    end
end

fprintf('--- (a) Macroscopic discrete H^1 and L^inf errors, and CPU time ---\n');
fprintf('%4s %4s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %8s %8s\n', ...
    'M', 'Mr', 'N', 'E_T(H1)', 'Ord', 'E_Ca(H1)', 'Ord', 'E_W(H1)', 'Ord', ...
    'E_T(Inf)', 'Ord', 'E_Ca(Inf)', 'Ord', 'E_W(Inf)', 'Ord', 'CPU(s)', 'ms/step');
for idx = 1:nM
    M = M_list(idx); N = (M*M)/4;
    if idx == 1
        fprintf('%4d %4d %5d | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s | %8.4f %8.4f\n', ...
            M, M, N, err1(idx,2), '--', err1(idx,5), '--', err1(idx,8), '--', ...
            err1(idx,3), '--', err1(idx,6), '--', err1(idx,9), '--', cpu1(idx), step1(idx));
    else
        ord = log2(err1(idx-1, :) ./ err1(idx, :));
        fprintf('%4d %4d %5d | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %8.4f %8.4f\n', ...
            M, M, N, err1(idx,2), ord(2), err1(idx,5), ord(5), err1(idx,8), ord(8), ...
            err1(idx,3), ord(3), err1(idx,6), ord(6), err1(idx,9), ord(9), cpu1(idx), step1(idx));
    end
end

fprintf('\n--- (b) Radial space-radius errors, conservative flux L^2_t(L^2_x), macro L^2, conservation & enthalpy ---\n');
fprintf('%4s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %9s %10s %9s\n', ...
    'Mr', 'N', 'E_eta', 'Ord', 'E_dr_eta', 'Ord', 'E_q(L2t)', 'Ord', ...
    'E_T(L2)', 'Ord', 'E_Ca(L2)', 'Ord', 'cons_res', 'bdry_drift', 'enth_res');
for idx = 1:nM
    M = M_list(idx); N = (M*M)/4;
    if idx == 1
        fprintf('%4d %5d | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s | %9.2e %10.2e %9.2e\n', ...
            M, N, err1(idx,10), '--', err1(idx,11), '--', err1(idx,12), '--', ...
            err1(idx,1), '--', err1(idx,4), '--', cons1(idx), drift1(idx), enth1(idx));
    else
        ord = log2(err1(idx-1, :) ./ err1(idx, :));
        fprintf('%4d %5d | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %9.2e %10.2e %9.2e\n', ...
            M, N, err1(idx,10), ord(10), err1(idx,11), ord(11), err1(idx,12), ord(12), ...
            err1(idx,1), ord(1), err1(idx,4), ord(4), cons1(idx), drift1(idx), enth1(idx));
    end
end

fprintf('\n--- Maximum cell Peclet numbers across simultaneous refinement (oscillation-free threshold: Pe <= 2) ---\n');
for idx = 1:nM
    fprintf('  M = %2d: max Pe_T = %.3e, max Pe_Ca = %.3e\n', M_list(idx), peT1(idx), peCa1(idx));
end

%% =================== Table 3(c): Independent Radial Refinement (H^1) ====
fprintf('\n=====================================================================================================================================\n');
fprintf('Table 3(c): Independent radial refinement (Te = 0.05, fixed M = 640, N = 20000, dt = 2.5e-6)\n');
fprintf('=====================================================================================================================================\n');
fprintf('%4s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s\n', ...
    'Mr', 'E_T(H1)', 'Ord', 'E_Ca(H1)', 'Ord', 'E_eta', 'Ord', 'E_dr_eta', 'Ord', 'E_q(L2t)', 'Ord');

prm_r    = prm;
prm_r.Te = 0.05;
Mr_list  = [4, 8, 16, 32, 64, 128];
err_r    = zeros(numel(Mr_list), 12);
for idx = 1:numel(Mr_list)
    Mr = Mr_list(idx);
    err_r(idx, :) = run_mms_solver(640, Mr, 20000, prm_r);
    if idx == 1
        fprintf('%4d | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s\n', ...
            Mr, err_r(idx,2), '--', err_r(idx,5), '--', err_r(idx,10), '--', err_r(idx,11), '--', err_r(idx,12), '--');
    else
        ord = log2(err_r(idx-1, :) ./ err_r(idx, :));
        fprintf('%4d | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f\n', ...
            Mr, err_r(idx,2), ord(2), err_r(idx,5), ord(5), err_r(idx,10), ord(10), err_r(idx,11), ord(11), err_r(idx,12), ord(12));
    end
end

%% =================== Table 3(d): Independent Spatial Refinement (dt >> dx^2)
fprintf('\n=====================================================================================================================================\n');
fprintf('Table 3(d): Independent spatial refinement at fixed large dt = 0.05 (Te = 1, N = 20, Mr = 100)\n');
fprintf('=====================================================================================================================================\n');
fprintf('%7s %6s %9s | %10s %5s | %10s %5s | %10s %5s | %10s %10s %10s\n', ...
    'Mc/Mf', 'dt/dxf', 'Fo_v', 'D_T(H1)', 'Ord', 'D_Ca(H1)', 'Ord', 'D_W(H1)', 'Ord', ...
    'E_T(H1)', 'E_Ca(H1)', 'E_W(H1)');

M_sp   = [10, 20, 40, 80, 160, 320];
N_sp   = 20;
Mr_sp  = 100;
dt_sp  = prm.Te / N_sp;
nSp    = numel(M_sp);
err_sp = zeros(nSp, 12);
sol_sp = cell(nSp, 1);

for idx = 1:nSp
    [err_sp(idx, :), ~, ~, ~, sol_sp{idx}] = run_mms_solver(M_sp(idx), Mr_sp, N_sp, prm, true);
end

prev_d = zeros(1, 3);
for idx = 1:nSp-1
    Mc  = M_sp(idx);
    Mf  = M_sp(idx+1);
    dxc = prm.L / Mc;
    dxf = prm.L / Mf;
    wxc = dxc * ones(Mc+1, 1); wxc(1) = 0.5*dxc; wxc(end) = 0.5*dxc;

    dT  = sol_sp{idx+1}.T_all(1:2:end, :)  - sol_sp{idx}.T_all;
    dCa = sol_sp{idx+1}.Ca_all(1:2:end, :) - sol_sp{idx}.Ca_all;
    dWt = sol_sp{idx+1}.Wt_all(1:2:end, :) - sol_sp{idx}.Wt_all;

    h1_T  = max(sqrt(sum(wxc .* (dT.^2),  1) + dxc * sum((diff(dT,  1, 1)/dxc).^2, 1)));
    h1_Ca = max(sqrt(sum(wxc .* (dCa.^2), 1) + dxc * sum((diff(dCa, 1, 1)/dxc).^2, 1)));
    h1_W  = max(sqrt(sum(wxc .* (dWt.^2), 1) + dxc * sum((diff(dWt, 1, 1)/dxc).^2, 1)));
    cur_d = [h1_T, h1_Ca, h1_W];

    Fo_v  = (prm.Da / prm.tau) * dt_sp / (dxf^2);
    if idx == 1
        fprintf('%3d/%3d %6.2f %9.2e | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %10.3e %10.3e\n', ...
            Mc, Mf, dt_sp/dxf, Fo_v, h1_T, '--', h1_Ca, '--', h1_W, '--', ...
            err_sp(idx+1, 2), err_sp(idx+1, 5), err_sp(idx+1, 8));
    else
        ord_d = log2(prev_d ./ cur_d);
        fprintf('%3d/%3d %6.2f %9.2e | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %10.3e %10.3e\n', ...
            Mc, Mf, dt_sp/dxf, Fo_v, h1_T, ord_d(1), h1_Ca, ord_d(2), h1_W, ord_d(3), ...
            err_sp(idx+1, 2), err_sp(idx+1, 5), err_sp(idx+1, 8));
    end
    prev_d = cur_d;
end

fprintf('Table 3(d) coarsest mesh (M = %d, dt = %.2f): max Pe_T = %.3e, max Pe_Ca = %.3e\n', ...
    M_sp(1), dt_sp, sol_sp{1}.max_PeT, sol_sp{1}.max_PeCa);

% Extra diagnostic: pure spatial refinement against exact solution (small dt)
fprintf('\n--- Diagnostic: Pure spatial refinement vs exact solution (Te = 0.05, Mr = 200, N = 20000) ---\n');
fprintf('%4s | %10s %5s | %10s %5s | %10s %5s\n', ...
    'M', 'E_T(H1)', 'Ord', 'E_Ca(H1)', 'Ord', 'E_W(H1)', 'Ord');
M_pure   = [10, 20, 40, 80, 160, 320];
err_pure = zeros(numel(M_pure), 12);
for idx = 1:numel(M_pure)
    err_pure(idx, :) = run_mms_solver(M_pure(idx), 200, 20000, prm_r);
    if idx == 1
        fprintf('%4d | %10.3e %5s | %10.3e %5s | %10.3e %5s\n', ...
            M_pure(idx), err_pure(idx,2), '--', err_pure(idx,5), '--', err_pure(idx,8), '--');
    else
        ord_p = log2(err_pure(idx-1, :) ./ err_pure(idx, :));
        fprintf('%4d | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f\n', ...
            M_pure(idx), err_pure(idx,2), ord_p(2), err_pure(idx,5), ord_p(5), err_pure(idx,8), ord_p(8));
    end
end

%% =================== Table 4: Large Time-Step Refinement ================
fprintf('\n=====================================================================================================================================\n');
fprintf('Table 4: Large time-step temporal refinement (fixed M = Mr = 200, dx = dr = 5.0e-3)\n');
fprintf('=====================================================================================================================================\n');
fprintf('%4s %8s %9s %9s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %10s %5s | %8s %8s\n', ...
    'N', 'dt', 'M^(1/2)/N', 'Fo_v', 'E_T(H1)', 'Ord', 'E_Ca(H1)', 'Ord', ...
    'E_W(H1)', 'Ord', 'E_dr_eta', 'Ord', 'E_q(L2t)', 'Ord', 'CPU(s)', 'ms/step');

M_fix  = 200;
Mr_fix = 200;
dx_fix = prm.L / M_fix;
N_list = [10, 20, 40, 80, 160, 320];
err2   = zeros(numel(N_list), 12);

for idx = 1:numel(N_list)
    N    = N_list(idx);
    dt   = prm.Te / N;
    rat  = sqrt(M_fix) / N; % dimensionless ratio (dt/Te)/(dx/L)^(1/2)
    Fo_v = (prm.Da / prm.tau) * dt / (dx_fix^2);

    t0 = tic;
    err2(idx, :) = run_mms_solver(M_fix, Mr_fix, N, prm);
    t_one = toc(t0);
    if t_one < 0.2
        n_rep = min(30, max(5, ceil(0.2 / max(t_one, 1e-5))));
        t0 = tic;
        for r_i = 1:n_rep
            run_mms_solver(M_fix, Mr_fix, N, prm);
        end
        t_tot = toc(t0) / n_rep;
    else
        t_tot = t_one;
    end
    t_step_ms = 1e3 * t_tot / N;

    if idx == 1
        fprintf('%4d %8.5f %9.3f %9.2e | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s | %10.3e %5s | %8.4f %8.4f\n', ...
            N, dt, rat, Fo_v, err2(idx,2), '--', err2(idx,5), '--', err2(idx,8), '--', ...
            err2(idx,11), '--', err2(idx,12), '--', t_tot, t_step_ms);
    else
        ord = log2(err2(idx-1, :) ./ err2(idx, :));
        fprintf('%4d %8.5f %9.3f %9.2e | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %10.3e %5.2f | %8.4f %8.4f\n', ...
            N, dt, rat, Fo_v, err2(idx,2), ord(2), err2(idx,5), ord(5), err2(idx,8), ord(8), ...
            err2(idx,11), ord(11), err2(idx,12), ord(12), t_tot, t_step_ms);
    end
end
fprintf('=====================================================================================================================================\n');

%% =================== Publication-Quality Figures ========================
dx_list = prm.L ./ M_list;
dt_list = prm.Te ./ N_list;

c_blue   = [0.00, 0.45, 0.74];
c_red    = [0.85, 0.33, 0.10];
c_green  = [0.18, 0.63, 0.17];
c_purple = [0.49, 0.18, 0.56];
c_gold   = [0.93, 0.69, 0.13];
c_cyan   = [0.30, 0.75, 0.93];

% ---------------- Fig. 1: Log-Log Convergence (H^1, Radial, Flux) --------
fig1 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2, 2, 18.8, 8.4]);
tl1  = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Simultaneous refinement (slope 2)
ax1 = nexttile(tl1);
loglog(dx_list, err1(:,2),  '-o',  'Color', c_blue,   'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w'); hold on;
loglog(dx_list, err1(:,5),  '-s',  'Color', c_red,    'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
loglog(dx_list, err1(:,8),  '-^',  'Color', c_green,  'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
loglog(dx_list, err1(:,10), '--d', 'Color', c_purple, 'LineWidth', 1.4, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
loglog(dx_list, err1(:,11), '--v', 'Color', c_gold,   'LineWidth', 1.4, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
loglog(dx_list, err1(:,12), '-.p', 'Color', c_cyan,   'LineWidth', 1.4, 'MarkerSize', 7, 'MarkerFaceColor', 'w');
ref2_scale = 0.55 * min(err1(1, [2, 5, 8, 10, 11, 12])) / (dx_list(1)^2);
loglog(dx_list, ref2_scale * dx_list.^2, 'k:', 'LineWidth', 1.6);
hold off;
grid on; box on;
set(ax1, 'FontName', 'Times New Roman', 'FontSize', 11, 'LineWidth', 0.9);
xlim([2.2e-3, 1.5e-1]);
ylim([10^(floor(log10(min(err1(end, [2,5,8,10,11,12]))))-0.3), 10^(ceil(log10(max(err1(1, [2,5,8,10,11,12]))))+0.6)]);
xlabel('$\Delta x = \Delta r$', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('Discrete error', 'Interpreter', 'latex', 'FontSize', 13);
title('(a) Simultaneous refinement ($\Delta t = 4\Delta x^2$)', 'Interpreter', 'latex', 'FontSize', 12);
legend({'$E_{T,H^1}$', '$E_{C_a,H^1}$', '$E_{\tilde{W},H^1}$', '$E_\eta$', '$E_{\delta_r\eta}$', '$E_q$', '$\mathcal{O}(\Delta x^2)$'}, ...
    'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 9.0, 'NumColumns', 2, 'Box', 'on');

% Panel (b): Temporal refinement (slope 1)
ax2 = nexttile(tl1);
loglog(dt_list, err2(:,2),  '-o',  'Color', c_blue,   'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w'); hold on;
loglog(dt_list, err2(:,5),  '-s',  'Color', c_red,    'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
loglog(dt_list, err2(:,8),  '-^',  'Color', c_green,  'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
loglog(dt_list, err2(:,11), '--v', 'Color', c_gold,   'LineWidth', 1.4, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
loglog(dt_list, err2(:,12), '-.p', 'Color', c_cyan,   'LineWidth', 1.4, 'MarkerSize', 7, 'MarkerFaceColor', 'w');
ref1_scale = 0.55 * min(err2(1, [2, 5, 8, 11, 12])) / dt_list(1);
loglog(dt_list, ref1_scale * dt_list, 'k:', 'LineWidth', 1.6);
hold off;
grid on; box on;
set(ax2, 'FontName', 'Times New Roman', 'FontSize', 11, 'LineWidth', 0.9);
xlim([2.2e-3, 1.5e-1]);
ylim([10^(floor(log10(min(err2(end, [2,5,8,11,12]))))-0.3), 10^(ceil(log10(max(err2(1, [2,5,8,11,12]))))+0.6)]);
xlabel('$\Delta t$', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('Discrete error', 'Interpreter', 'latex', 'FontSize', 13);
title('(b) Temporal refinement ($M = M_r = 200$)', 'Interpreter', 'latex', 'FontSize', 12);
legend({'$E_{T,H^1}$', '$E_{C_a,H^1}$', '$E_{\tilde{W},H^1}$', '$E_{\delta_r\eta}$', '$E_q$', '$\mathcal{O}(\Delta t)$'}, ...
    'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 9.0, 'NumColumns', 2, 'Box', 'on');

out1_pdf = fullfile('figs', 'Fig_MMS_NonNorm_Convergence.pdf');
out1_png = fullfile('figs', 'Fig_MMS_NonNorm_Convergence.png');
exportgraphics(fig1, out1_pdf, 'ContentType', 'vector');
exportgraphics(fig1, out1_png, 'Resolution', 600);

% ---------------- Fig. 2: Temporal Error Evolution & Pointwise Profiles --
fig2 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2, 11, 19.6, 8.4]);
tl2  = tiledlayout(1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

% Panel (a): Temporal evolution of H^1, radial, and flux errors (M=Mr=40, N=400)
ax3 = nexttile(tl2);
plot(diag_mid.t, 1e4*diag_mid.eH1_hist,   '-',  'Color', c_blue,   'LineWidth', 1.6); hold on;
plot(diag_mid.t, 1e4*diag_mid.xiH1_hist,  '-',  'Color', c_red,    'LineWidth', 1.6);
plot(diag_mid.t, 1e4*diag_mid.ztH1_hist,  '-',  'Color', c_green,  'LineWidth', 1.6);
plot(diag_mid.t, 1e4*diag_mid.eta_hist,   '--', 'Color', c_purple, 'LineWidth', 1.5);
plot(diag_mid.t, 1e4*diag_mid.q_hist,     '-.', 'Color', c_cyan,   'LineWidth', 1.5);
hold off;
grid on; box on;
set(ax3, 'FontName', 'Times New Roman', 'FontSize', 11, 'LineWidth', 0.9);
xlim([0, prm.Te]);
ymax3 = 1.52 * 1e4 * max([max(diag_mid.eH1_hist), max(diag_mid.xiH1_hist), ...
    max(diag_mid.ztH1_hist), max(diag_mid.eta_hist), max(diag_mid.q_hist)]);
ylim([0, ymax3]);
xlabel('Time $t$', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('Discrete error norm ($\times 10^{-4}$)', 'Interpreter', 'latex', 'FontSize', 12.5);
title('(a) Temporal evolution of errors ($M=M_r=40$)', 'Interpreter', 'latex', 'FontSize', 12);
legend({'$\|e^k\|_{H^1}$', '$\|\xi^k\|_{H^1}$', '$\|\zeta^k\|_{H^1}$', '$\|\eta^k\|_{x,r}$', '$\|\hat{q}_\eta^k\|$'}, ...
    'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 9.0, 'NumColumns', 2, 'Box', 'on');

% Panel (b): Pointwise spatial & radial error profiles at t = 1
ax4 = nexttile(tl2);
plot(diag_mid.x, 1e4*diag_mid.e_end,    '-o',  'Color', c_blue,   'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerIndices', 1:4:numel(diag_mid.x)); hold on;
plot(diag_mid.x, 1e4*diag_mid.xi_end,   '-s',  'Color', c_red,    'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerIndices', 1:4:numel(diag_mid.x));
plot(diag_mid.x, 1e4*diag_mid.zeta_end, '-^',  'Color', c_green,  'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerIndices', 1:4:numel(diag_mid.x));
plot(diag_mid.r, 1e4*diag_mid.eta_end,  '--v', 'Color', c_gold,   'LineWidth', 1.5, 'MarkerSize', 4.5, 'MarkerIndices', 1:4:numel(diag_mid.r));
hold off;
grid on; box on;
set(ax4, 'FontName', 'Times New Roman', 'FontSize', 11, 'LineWidth', 0.9);
xlim([0, 1]);
ymax4 = 1.25 * 1e4 * max([max(diag_mid.e_end), max(diag_mid.xi_end), max(diag_mid.zeta_end), max(diag_mid.eta_end)]);
ylim([0, ymax4]);
xlabel('Coordinate $x$ or $r$ ($L = R_f = 1$)', 'Interpreter', 'latex', 'FontSize', 12.5);
ylabel('Pointwise error at $t = 1$ ($\times 10^{-4}$)', 'Interpreter', 'latex', 'FontSize', 12.5);
title('(b) Pointwise errors at $t = 1$', 'Interpreter', 'latex', 'FontSize', 12);
legend({'$|e_j^N|$', '$|\xi_j^N|$', '$|\zeta_j^N|$', '$|\eta_{0,i}^N|$'}, ...
    'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 9.2, 'Box', 'on');

out2_pdf = fullfile('figs', 'Fig_MMS_NonNorm_ErrorBehavior.pdf');
out2_png = fullfile('figs', 'Fig_MMS_NonNorm_ErrorBehavior.png');
exportgraphics(fig2, out2_pdf, 'ContentType', 'vector');
exportgraphics(fig2, out2_png, 'Resolution', 600);

fprintf('\nSaved figures to:\n  %s\n  %s\n', out1_pdf, out2_pdf);
end

%% ========================================================================
% Core Linearly Implicit Static-Condensed FVM Solver for Example 1
% Unified full tangent phase-change rate Gamma_ce^{k+1} across T, Ca, W
% Cost per step: O(M*Mr) via prefactored banded A_r + O(M) 2x2 block-Thomas
% =========================================================================
function [err_vec, max_cons_res, max_bdry_drift, max_enth_res, diag] = run_mms_solver(M, Mr, N, p, save_hist)
if nargin < 5
    save_hist = false;
end
dx = p.L / M;
dr = p.Rf / Mr;
dt = p.Te / N;

x = linspace(0, p.L, M+1)';
r = linspace(0, p.Rf, Mr+1); % row vector (1 x Mr+1)
wx = dx * ones(M+1, 1); wx(1) = 0.5*dx; wx(end) = 0.5*dx;

% Exact cylindrical radial weights summing to Rf^2 / 2
wr = zeros(Mr+1, 1);
wr(1)    = dr^2 / 8.0;
wr(2:Mr) = r(2:Mr)' * dr;
r_lh     = (Mr - 0.5) * dr;
wr(Mr+1) = 0.5 * (p.Rf^2 - r_lh^2);
r_half   = ((1:Mr) - 0.5)' * dr;

% Constant radial M-matrix A_r (Mr x Mr) and static-condensation basis phi
df = p.df;
ar = zeros(Mr, 1); br = zeros(Mr, 1); cr = zeros(Mr, 1);
br(1) = 1.0 + 4.0*df*dt / dr^2;
cr(1) = -4.0*df*dt / dr^2;
for q = 2:Mr
    rq = (q - 1) * dr;
    rm = (q - 1.5) * dr;
    rp = (q - 0.5) * dr;
    ar(q) = -df*dt*rm / (rq*dr^2);
    br(q) = 1.0 + df*dt*(rm + rp) / (rq*dr^2);
    if q < Mr
        cr(q) = -df*dt*rp / (rq*dr^2);
    end
end
gamma_r = df*dt*r_lh / (((Mr - 1)*dr) * dr^2);
Ar  = spdiags([[ar(2:end); 0], br, [0; cr(1:end-1)]], [-1, 0, 1], Mr, Mr);
dAr = decomposition(Ar, 'banded');

rhs_phi = zeros(Mr, 1); rhs_phi(Mr) = gamma_r;
phi_int = dAr \ rhs_phi;
kappa_r = (2.0 / p.Rf^2) * (df*r_lh*(1.0 - phi_int(Mr))/dr + wr(Mr+1)/dt);

% Exact radial eigenfunction J_0(z_0 r / R_f)
J0_r = besselj(0, p.z0 * r / p.Rf);

% Compatible initial data at t = 0
T  = T_ex(x, 0, p);
Ca = Ca_ex(x, 0, p);
Wt = W_ex(x, 0, p);
[g0, ~, ~] = g_and_derivs(x, 0, p);
Cfp = g0 + h_ex(x, 0, p) * J0_r;

err_max        = zeros(1, 11);
sum_q2         = 0.0;
max_cons_res   = 0.0;
max_bdry_drift = 0.0;
max_enth_res   = 0.0;

max_PeT  = 0.0;
max_PeCa = 0.0;

need_diag = (nargout >= 5);
if need_diag
    eH1_hist  = zeros(N+1, 1);
    xiH1_hist = zeros(N+1, 1);
    ztH1_hist = zeros(N+1, 1);
    eta_hist  = zeros(N+1, 1);
    q_hist    = zeros(N+1, 1);
end

if save_hist
    T_all  = zeros(M+1, N+1); T_all(:, 1)  = T;
    Ca_all = zeros(M+1, N+1); Ca_all(:, 1) = Ca;
    Wt_all = zeros(M+1, N+1); Wt_all(:, 1) = Wt;
end

idx_int    = (2:M)';
Rt_out     = p.Rt1 + 1.0/p.ht;
Rd_out     = p.Rd1 + 1.0/p.hc;
phi_s      = 1.0 - p.eps0;         % constant dry-fiber volume fraction
rho_dry    = p.rho * phi_s;        % constant dry-fiber mass density rho*(1-eps0)

dTT  = zeros(M+1, 1); dCC  = zeros(M+1, 1);
subT = zeros(M, 1);   supT = zeros(M, 1);
subC = zeros(M, 1);   supC = zeros(M, 1);
rhsT = zeros(M+1, 1); rhsC = zeros(M+1, 1);
aW   = zeros(M+1, 1); bW   = zeros(M+1, 1); cW = zeros(M+1, 1); dW = zeros(M+1, 1);

for k = 0:N-1
    tk  = k * dt;
    tk1 = (k + 1) * dt;

    % Lagged radial mean C_f^k and macroscopic coefficients
    Cf_avg = (2.0 / p.Rf^2) * (Cfp * wr);
    eps_k  = p.eps0 - (p.rho/p.rhow)*Wt*phi_s;

    Ps  = Psat_f(T);
    dPs = dPsat_f(T);
    Pv  = p.Rv * Ca .* T;
    RH  = Pv ./ Ps;
    g_k = p.rho * Weq_f(RH, p);
    dWe = dWeq_f(RH, p);
    alpha_Ca = p.rho * dWe .* (p.Rv * T ./ Ps);
    alpha_T  = p.rho * dWe .* RH .* (dPs./Ps - 1.0./T);

    Wtot = Wt + Cf_avg / p.rho;
    Cv   = Cv_f(eps_k, Wtot, p);
    Ke   = Ke_f(eps_k, Wtot, p);
    D    = (p.Da / p.tau) * eps_k;
    Dw   = rho_dry * (p.c_dl * (Wt.^(1/3)));
    lam  = lam_f(x, tk, p);

    epsf = 0.5 * (eps_k(1:M) + eps_k(2:M+1));
    uf   = -p.Kx_mu * diff(Pv) / dx;
    Af   = -epsf .* uf * p.Cva;
    Bf   = -epsf .* uf;
    Kef  = 0.5 * (Ke(1:M) + Ke(2:M+1));
    Df   = 0.5 * (D(1:M)  + D(2:M+1));
    Dwf  = 0.5 * (Dw(1:M) + Dw(2:M+1));

    max_PeT  = max(max_PeT,  max(abs(Af) * dx ./ Kef));
    max_PeCa = max(max_PeCa, max(abs(Bf) * dx ./ Df));

    % Unified full-tangent linearization of Gamma_ce in (T, Ca)
    fac     = p.gam0 * sqrt((1.0 - p.eps0) * (1.0 - eps_k));
    Ace     = fac .* Ps ./ sqrt(T);
    Hce     = fac .* (p.Rv * sqrt(T));
    Gce     = -Ace + Hce .* Ca;
    dGce_dT = fac .* (-(dPs.*sqrt(T) - Ps./(2.0*sqrt(T)))./T + p.Rv*Ca./(2.0*sqrt(T)));
    ce0     = Gce - dGce_dT.*T - Hce.*Ca; % = -Ace - dGce_dT.*T

    % Exact MMS sources & boundary data at t_{k+1}
    [fT, fCa, fW] = macro_sources_ex(x, tk1, p);
    [Tin, Tenv, Ca0, Cae] = bdry_ex(tk1, p);
    [~, gt_x, ~] = g_and_derivs(x, tk1, p);
    hc_x = h_t_ex(x, tk1, p) + df*(p.z0/p.Rf)^2 * h_ex(x, tk1, p);
    fCfp = gt_x + hc_x * J0_r;

    % Homogeneous-BC radial solve for all M+1 nodes at once
    rhs_ring = Cfp(:, 1:Mr)' + dt * fCfp(:, 1:Mr)';
    Cfp_ring = (dAr \ rhs_ring)';

    % Static condensation of conservative radial flux q_hat^{k+1}
    beta_r = (2.0 / p.Rf^2) * ( ...
        df*r_lh*Cfp_ring(:, Mr)/dr + wr(Mr+1)*(Cfp(:, Mr+1)/dt + fCfp(:, Mr+1)));
    q0   = kappa_r*(g_k - alpha_Ca.*Ca + alpha_T.*T) - beta_r;
    s_Ca = phi_s * (kappa_r * alpha_Ca);
    s_T  = phi_s * (kappa_r * alpha_T);
    s0   = phi_s * q0;

    % Assemble coupled 2x2 block-tridiagonal system for (T^{k+1}, Ca^{k+1})
    dTC = -lam .* (s_Ca + Hce);
    dCT = dGce_dT - s_T;

    % j = 0 (index 1)
    dTT(1)  = Cv(1)/dt + Af(1)/dx + 2.0*Kef(1)/dx^2 + 2.0/(dx*p.Rt0) - lam(1)*dGce_dT(1) + lam(1)*s_T(1);
    supT(1) = -Af(1)/dx - 2.0*Kef(1)/dx^2;
    rhsT(1) = (Cv(1)/dt)*T(1) + 2.0*Tin/(dx*p.Rt0) + lam(1)*(ce0(1) + s0(1)) + fT(1);

    dCC(1)  = eps_k(1)/dt + Bf(1)/dx + 2.0*D(1)/dx^2 + 2.0/(dx*p.Rd0) + Hce(1) + s_Ca(1);
    supC(1) = -Bf(1)/dx - 2.0*D(1)/dx^2;
    rhsC(1) = (eps_k(1)/dt)*Ca(1) + 2.0*Ca0/(dx*p.Rd0) - ce0(1) - s0(1) + fCa(1);

    % Interior j = 1..M-1 (indices 2..M)
    Dbar = 0.5 * (Df(idx_int) + Df(idx_int-1));
    subT(idx_int-1) = Af(idx_int-1)/(2.0*dx) - Kef(idx_int-1)/dx^2;
    dTT(idx_int)    = Cv(idx_int)/dt + (Af(idx_int) - Af(idx_int-1))/(2.0*dx) ...
                      + (Kef(idx_int) + Kef(idx_int-1))/dx^2 - lam(idx_int).*dGce_dT(idx_int) + lam(idx_int).*s_T(idx_int);
    supT(idx_int)   = -Af(idx_int)/(2.0*dx) - Kef(idx_int)/dx^2;
    rhsT(idx_int)   = (Cv(idx_int)/dt).*T(idx_int) + lam(idx_int).*(ce0(idx_int) + s0(idx_int)) + fT(idx_int);

    subC(idx_int-1) = Bf(idx_int-1)/(2.0*dx) - Dbar/dx^2;
    dCC(idx_int)    = eps_k(idx_int)/dt + (Bf(idx_int) - Bf(idx_int-1))/(2.0*dx) ...
                      + 2.0*Dbar/dx^2 + Hce(idx_int) + s_Ca(idx_int);
    supC(idx_int)   = -Bf(idx_int)/(2.0*dx) - Dbar/dx^2;
    rhsC(idx_int)   = (eps_k(idx_int)/dt).*Ca(idx_int) - ce0(idx_int) - s0(idx_int) + fCa(idx_int);

    % j = M (index M+1)
    subT(M)   = Af(M)/dx - 2.0*Kef(M)/dx^2;
    dTT(M+1)  = Cv(M+1)/dt - Af(M)/dx + 2.0*Kef(M)/dx^2 + 2.0/(dx*Rt_out) - lam(M+1)*dGce_dT(M+1) + lam(M+1)*s_T(M+1);
    rhsT(M+1) = (Cv(M+1)/dt)*T(M+1) + 2.0*Tenv/(dx*Rt_out) + lam(M+1)*(ce0(M+1) + s0(M+1)) + fT(M+1);

    subC(M)   = Bf(M)/dx - 2.0*D(M+1)/dx^2;
    dCC(M+1)  = eps_k(M+1)/dt - Bf(M)/dx + 2.0*D(M+1)/dx^2 + 2.0/(dx*Rd_out) + Hce(M+1) + s_Ca(M+1);
    rhsC(M+1) = (eps_k(M+1)/dt)*Ca(M+1) + 2.0*Cae/(dx*Rd_out) - ce0(M+1) - s0(M+1) + fCa(M+1);

    % Direct O(M) 2x2 block-Thomas solve
    [T_new, Ca_new] = solve_block_tridiag2(subT, dTT, supT, dTC, dCT, subC, dCC, supC, rhsT, rhsC);

    % Recover radial field explicitly via tangent BC and superposition
    Cfp_b_new = g_k + alpha_Ca.*(Ca_new - Ca) - alpha_T.*(T_new - T);
    Cfp_new   = [Cfp_ring + Cfp_b_new * phi_int', Cfp_b_new];

    % Conservative radial flux & exact discrete conservation residual
    q_hat_dir  = (2.0 / p.Rf^2) * ( ...
        df*r_lh*(Cfp_new(:, Mr+1) - Cfp_new(:, Mr))/dr ...
        + wr(Mr+1)*((Cfp_new(:, Mr+1) - Cfp(:, Mr+1))/dt - fCfp(:, Mr+1)));
    Cf_avg_new = (2.0 / p.Rf^2) * (Cfp_new * wr);
    fCfp_avg   = (2.0 / p.Rf^2) * (fCfp * wr);
    max_cons_res = max(max_cons_res, max(abs(q_hat_dir - ((Cf_avg_new - Cf_avg)/dt - fCfp_avg))));

    % Tangent boundary drift vs nonlinear equilibrium g(T^{k+1}, Ca^{k+1})
    RH_new = p.Rv * Ca_new .* T_new ./ Psat_f(T_new);
    max_bdry_drift = max(max_bdry_drift, max(abs(Cfp_b_new - p.rho*Weq_f(RH_new, p))));

    % Unified full tangent phase-change rate Gamma_ce^{k+1} & enthalpy consistency check
    Gce_k1       = ce0 + dGce_dT.*T_new + Hce.*Ca_new;
    Gce_from_inc = Gce + dGce_dT.*(T_new - T) + Hce.*(Ca_new - Ca);
    max_enth_res = max(max_enth_res, max(abs(lam .* (Gce_from_inc - Gce_k1))));

    % Sequential scalar tridiagonal solve for W_tilde^{k+1} using unified Gamma_ce^{k+1}
    bW(1)  = rho_dry/dt + 2.0*Dwf(1)/dx^2;
    cW(1)  = -2.0*Dwf(1)/dx^2;
    dW(1)  = (rho_dry/dt)*Wt(1) + Gce_k1(1) + fW(1);

    Dwbar       = 0.5 * (Dwf(idx_int) + Dwf(idx_int-1));
    aW(idx_int) = -Dwbar/dx^2;
    bW(idx_int) = rho_dry/dt + 2.0*Dwbar/dx^2;
    cW(idx_int) = -Dwbar/dx^2;
    dW(idx_int) = (rho_dry/dt)*Wt(idx_int) + Gce_k1(idx_int) + fW(idx_int);

    aW(M+1) = -2.0*Dwf(M)/dx^2;
    bW(M+1) = rho_dry/dt + 2.0*Dwf(M)/dx^2;
    dW(M+1) = (rho_dry/dt)*Wt(M+1) + Gce_k1(M+1) + fW(M+1);
    Wt_new  = solve_tridiag(aW, bW, cW, dW);

    % Advance state
    T = T_new; Ca = Ca_new; Wt = Wt_new; Cfp = Cfp_new;

    if save_hist
        T_all(:, k+2)  = T;
        Ca_all(:, k+2) = Ca;
        Wt_all(:, k+2) = Wt;
    end

    % Evaluate errors in Theorem 1 norms
    e  = T_ex(x, tk1, p)  - T;
    xi = Ca_ex(x, tk1, p) - Ca;
    zt = W_ex(x, tk1, p)  - Wt;
    [g_ex, ~, ~] = g_and_derivs(x, tk1, p);
    eta = (g_ex + h_ex(x, tk1, p) * J0_r) - Cfp;
    eq  = q_ex(x, tk1, p) - q_hat_dir;

    e_L2  = sqrt(sum(wx .* e.^2));  e_H1  = sqrt(e_L2^2  + dx*sum((diff(e)/dx).^2));  e_Inf  = max(abs(e));
    xi_L2 = sqrt(sum(wx .* xi.^2)); xi_H1 = sqrt(xi_L2^2 + dx*sum((diff(xi)/dx).^2)); xi_Inf = max(abs(xi));
    zt_L2 = sqrt(sum(wx .* zt.^2)); zt_H1 = sqrt(zt_L2^2 + dx*sum((diff(zt)/dx).^2)); zt_Inf = max(abs(zt));

    eta_r2  = (eta.^2) * wr;
    dr_eta  = diff(eta, 1, 2) / dr;
    deta_r2 = (dr_eta.^2) * (r_half * dr);
    eta_xr  = sqrt(sum(wx .* eta_r2));
    deta_xr = sqrt(sum(wx .* deta_r2));
    q_L2_k  = sqrt(sum(wx .* eq.^2));

    cur = [e_L2, e_H1, e_Inf, xi_L2, xi_H1, xi_Inf, zt_L2, zt_H1, zt_Inf, eta_xr, deta_xr];
    err_max = max(err_max, cur);
    sum_q2  = sum_q2 + dt * (q_L2_k^2);

    if need_diag
        eH1_hist(k+2)  = e_H1;
        xiH1_hist(k+2) = xi_H1;
        ztH1_hist(k+2) = zt_H1;
        eta_hist(k+2)  = eta_xr;
        q_hist(k+2)    = q_L2_k;
    end
end

err_vec = [err_max, sqrt(sum_q2)];

if need_diag
    diag.t         = (0:N)' * dt;
    diag.x         = x;
    diag.r         = r';
    diag.eH1_hist  = eH1_hist;
    diag.xiH1_hist = xiH1_hist;
    diag.ztH1_hist = ztH1_hist;
    diag.eta_hist  = eta_hist;
    diag.q_hist    = q_hist;
    diag.e_end     = abs(e);
    diag.xi_end    = abs(xi);
    diag.zeta_end  = abs(zt);
    diag.eta_end   = abs(eta(1, :)');

    diag.max_PeT   = max_PeT;
    diag.max_PeCa  = max_PeCa;

    if save_hist
        diag.T_all  = T_all;
        diag.Ca_all = Ca_all;
        diag.Wt_all = Wt_all;
    end
else
    diag = struct();
end
end

%% ===================== MMS Exact Solutions & Helpers ====================
function v = T_ex(x, t, p),    v = 2.0 + 0.3*exp(-0.5*t)*cos(pi*x/p.L) + 0.1*exp(-t)*sin(pi*x/p.L); end
function v = T_t_ex(x, t, p),  v = -0.15*exp(-0.5*t)*cos(pi*x/p.L) - 0.1*exp(-t)*sin(pi*x/p.L); end
function v = T_x_ex(x, t, p),  v = -0.3*(pi/p.L)*exp(-0.5*t)*sin(pi*x/p.L) + 0.1*(pi/p.L)*exp(-t)*cos(pi*x/p.L); end
function v = T_xx_ex(x, t, p), v = -0.3*(pi/p.L)^2*exp(-0.5*t)*cos(pi*x/p.L) - 0.1*(pi/p.L)^2*exp(-t)*sin(pi*x/p.L); end

function v = Ca_ex(x, t, p),    v = 0.7 + 0.15*exp(-0.4*t)*sin(pi*x/p.L) + 0.1*exp(-0.8*t)*cos(pi*x/p.L); end
function v = Ca_t_ex(x, t, p),  v = -0.06*exp(-0.4*t)*sin(pi*x/p.L) - 0.08*exp(-0.8*t)*cos(pi*x/p.L); end
function v = Ca_x_ex(x, t, p),  v = 0.15*(pi/p.L)*exp(-0.4*t)*cos(pi*x/p.L) - 0.1*(pi/p.L)*exp(-0.8*t)*sin(pi*x/p.L); end
function v = Ca_xx_ex(x, t, p), v = -0.15*(pi/p.L)^2*exp(-0.4*t)*sin(pi*x/p.L) - 0.1*(pi/p.L)^2*exp(-0.8*t)*cos(pi*x/p.L); end

function v = W_ex(x, t, p),    v = 0.2 + 0.05*exp(-0.6*t)*cos(pi*x/p.L); end
function v = W_t_ex(x, t, p),  v = -0.03*exp(-0.6*t)*cos(pi*x/p.L); end
function v = W_x_ex(x, t, p),  v = -0.05*(pi/p.L)*exp(-0.6*t)*sin(pi*x/p.L); end
function v = W_xx_ex(x, t, p), v = -0.05*(pi/p.L)^2*exp(-0.6*t)*cos(pi*x/p.L); end

function v = h_ex(x, t, p),   v = p.h_amp * cos(pi*x/p.L) * cos(pi*t); end
function v = h_t_ex(x, t, p), v = -p.h_amp * pi * cos(pi*x/p.L) * sin(pi*t); end
function v = h_x_ex(x, t, p), v = -p.h_amp * (pi/p.L) * sin(pi*x/p.L) * cos(pi*t); end

function v = lam_f(x, t, p),  v = 1.5 + 0.2*cos(pi*x/p.L)*exp(-t); end
function v = Psat_f(T),       v = exp(3.5 - 6.0./T); end
function v = dPsat_f(T),      v = exp(3.5 - 6.0./T) .* (6.0 ./ T.^2); end

function v = Weq_f(RH, p)
    u1 = 1.0 - p.Kgab*RH;
    u2 = 1.0 + (p.Cgab - 1.0)*p.Kgab*RH;
    v  = (p.Wm*p.Cgab*p.Kgab*RH) ./ (u1 .* u2);
end
function v = dWeq_f(RH, p)
    u1 = 1.0 - p.Kgab*RH;
    u2 = 1.0 + (p.Cgab - 1.0)*p.Kgab*RH;
    v  = (p.Wm*p.Cgab*p.Kgab*(1.0 + (p.Cgab - 1.0)*(p.Kgab*RH).^2)) ./ ((u1 .* u2).^2);
end
function v = Cv_f(eps_k, Wtot, p)
    rW = (p.rho/p.rhow)*Wtot;
    v  = eps_k*p.Cva + (1.0 - eps_k).*(p.Cvf + rW*p.Cvw)./(1.0 + rW);
end
function v = Ke_f(eps_k, Wtot, p)
    rW = (p.rho/p.rhow)*Wtot;
    v  = eps_k*p.kg + (1.0 - eps_k).*(p.kf + rW*p.kw)./(1.0 + rW);
end

function [g, gt, gx] = g_and_derivs(x, t, p)
    T = T_ex(x,t,p); Tt = T_t_ex(x,t,p); Tx = T_x_ex(x,t,p);
    Ca = Ca_ex(x,t,p); Cat = Ca_t_ex(x,t,p); Cax = Ca_x_ex(x,t,p);
    Ps = Psat_f(T); dPs = dPsat_f(T);
    RH   = p.Rv*Ca.*T ./ Ps;
    RH_t = p.Rv*((Cat.*T + Ca.*Tt).*Ps - Ca.*T.*dPs.*Tt) ./ Ps.^2;
    RH_x = p.Rv*((Cax.*T + Ca.*Tx).*Ps - Ca.*T.*dPs.*Tx) ./ Ps.^2;
    We = Weq_f(RH, p); dWe = dWeq_f(RH, p);
    g  = p.rho * We;
    gt = p.rho * dWe .* RH_t;
    gx = p.rho * dWe .* RH_x;
end

function [Cf, Cf_x] = Cf_avg_ex(x, t, p)
    [g, ~, gx] = g_and_derivs(x, t, p);
    cJ   = 2.0 * p.J1_z0 / p.z0;
    Cf   = g  + cJ * h_ex(x, t, p);
    Cf_x = gx + cJ * h_x_ex(x, t, p);
end

function v = q_ex(x, t, p)
    v = -(2.0 * p.df * p.z0 * p.J1_z0 / p.Rf^2) * h_ex(x, t, p);
end

function [fT, fCa, fW] = macro_sources_ex(x, t, p)
    T = T_ex(x,t,p); Tt = T_t_ex(x,t,p); Tx = T_x_ex(x,t,p); Txx = T_xx_ex(x,t,p);
    Ca = Ca_ex(x,t,p); Cat = Ca_t_ex(x,t,p); Cax = Ca_x_ex(x,t,p); Caxx = Ca_xx_ex(x,t,p);
    Wt = W_ex(x,t,p); Wtt = W_t_ex(x,t,p); Wtx = W_x_ex(x,t,p); Wtxx = W_xx_ex(x,t,p);
    u     = -p.Kx_mu * p.Rv * (Cax.*T + Ca.*Tx);
    lam   = lam_f(x, t, p);
    eps_k = p.eps0 - (p.rho/p.rhow)*Wt*(1.0 - p.eps0);
    eps_x = -(p.rho/p.rhow)*(1.0 - p.eps0)*Wtx;
    Ps    = Psat_f(T);
    [Cf, Cf_x] = Cf_avg_ex(x, t, p);
    Wtot   = Wt  + Cf   / p.rho;
    Wtot_x = Wtx + Cf_x / p.rho;
    rW   = (p.rho/p.rhow)*Wtot;
    rW_x = (p.rho/p.rhow)*Wtot_x;
    Q    = (p.kf + rW*p.kw) ./ (1.0 + rW);
    Q_x  = (p.kw - p.kf)*rW_x ./ (1.0 + rW).^2;
    Cv   = Cv_f(eps_k, Wtot, p);
    Ke   = Ke_f(eps_k, Wtot, p);
    Ke_x = eps_x.*(p.kg - Q) + (1.0 - eps_k).*Q_x;
    fac  = p.gam0 * sqrt((1.0 - p.eps0)*(1.0 - eps_k));
    Gce  = fac .* (-Ps./sqrt(T) + p.Rv*sqrt(T).*Ca);
    Gs   = (1.0 - p.eps0) * q_ex(x, t, p);
    G    = Gce + Gs;
    fT   = Cv.*Tt + eps_k.*u*p.Cva.*Tx - (Ke_x.*Tx + Ke.*Txx) - lam.*G;
    fCa  = eps_k.*Cat + eps_k.*u.*Cax - (p.Da*eps_k/p.tau).*Caxx + G;
    fW   = p.rho*(1.0 - p.eps0)*Wtt - p.rho*(1.0 - p.eps0)*(p.c_dl*Wt.^(1/3)).*Wtxx - Gce;
end

function [Tin, Tenv, Ca0, Cae] = bdry_ex(t, p)
    T0 = T_ex(0,t,p); C0 = Ca_ex(0,t,p); W0 = W_ex(0,t,p);
    e0 = p.eps0 - (p.rho/p.rhow)*W0*(1.0 - p.eps0);
    [Cf0, ~] = Cf_avg_ex(0,t,p);
    Ke0 = Ke_f(e0, W0 + Cf0/p.rho, p);
    Tin = T0 - p.Rt0 * Ke0 * T_x_ex(0,t,p);
    Ca0 = C0 - p.Rd0 * (p.Da*e0/p.tau) * Ca_x_ex(0,t,p);

    TL = T_ex(p.L,t,p); CL = Ca_ex(p.L,t,p); WL = W_ex(p.L,t,p);
    eL = p.eps0 - (p.rho/p.rhow)*WL*(1.0 - p.eps0);
    [CfL, ~] = Cf_avg_ex(p.L,t,p);
    KeL = Ke_f(eL, WL + CfL/p.rho, p);
    Tenv = TL + (p.Rt1 + 1.0/p.ht) * KeL * T_x_ex(p.L,t,p);
    Cae  = CL + (p.Rd1 + 1.0/p.hc) * (p.Da*eL/p.tau) * Ca_x_ex(p.L,t,p);
end

%% ===================== O(M) Direct Linear Solvers =======================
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