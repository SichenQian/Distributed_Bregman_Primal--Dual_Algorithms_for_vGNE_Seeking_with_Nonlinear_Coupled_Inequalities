function run_simulations()
%RUN_SIMULATIONS Reproduce the three games in Section IV and write Table II.

t_start = tic;
out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% Ten-player communication graph, Fig. 2(a).
E10 = [1 4;1 5;1 7;1 10;2 3;2 7;2 9;2 10;3 5;3 7;3 8;4 6;4 7;4 8;5 6;5 9;6 8;6 9;8 10;9 10];
A10 = full(sparse(E10(:,1), E10(:,2), 1, 10, 10)); A10 = A10 + A10.';
L10 = diag(sum(A10,2)) - A10;
ev10 = sort(eig(L10));
a10 = 2.53326; b10 = 6.46674;
assert(a10 <= ev10(2) && b10 >= ev10(end), 'Outward Laplacian bounds violated.');

%% IV-A. Convex multi-resource edge allocation and scalability
fprintf('IV-A  Edge allocation and scalability\n');
N = 10; j10 = (1:N).';
[xi1, xi2, Xi1, Xi2] = det_seeds(N);

m_x = 2.0; h_x = 1.6;
q1 = 150; c_net1 = 3.0;
lam1_s = [6.0; 5.4]; m_l1 = [6.0; 6.0]; h_l1 = [6.0; 6.0];
x1_s = [1.85 + 0.20*(j10 - 5.5)/4.5,  1.95 + 0.18*cos(2*pi*(j10-1)/N)];
a1c = 24; k1c = 2.5; c12 = 2.0;
a2c = 22; k2c = 2.2; c21 = 1.8;
g1_tgt = [0.16*(j10 - 5.5), -0.14*(j10 - 5.5)];
B1c = a1c*x1_s(:,1) + k1c*x1_s(:,1).^2 + c12*x1_s(:,2) - g1_tgt(:,1);
B2c = c21*x1_s(:,1) + a2c*x1_s(:,2) + k2c*x1_s(:,2).^2 - g1_tgt(:,2);

x_slat1 = x1_s - 0.05;
g_slat1 = [sum(a1c*x_slat1(:,1) + k1c*x_slat1(:,1).^2 + c12*x_slat1(:,2) - B1c), ...
           sum(c21*x_slat1(:,1) + a2c*x_slat1(:,2) + k2c*x_slat1(:,2).^2 - B2c)];

J1_s = zeros(2,2,N);
x1_ref = zeros(N,2);
t0_ex = inf; j0_ex = 0;
for i = 1:N
    Ji = [a1c + 2*k1c*x1_s(i,1), c12; c21, a2c + 2*k2c*x1_s(i,2)];
    J1_s(:,:,i) = Ji;
    sv = svd(Ji); t0_ex = min(t0_ex, min(sv)^2); j0_ex = max(j0_ex, max(sv));
    Lx_i = L10(i,:)*x1_s;
    x1_ref(i,:) = x1_s(i,:) + (c_net1*Lx_i + (Ji.'*lam1_s).')/q1;
end
t0_1 = floor(t0_ex*10)/10; j0_1 = ceil(j0_ex*100)/100;
ell1 = q1 + c_net1*b10;
ell1_ext = hypot(q1 + 4*c_net1, 2*c_net1);
off1 = c_net1*sqrt(4);
c_Bianchi1 = (ell1_ext + (ell1 + ell1_ext)^2/(4*q1))/a10;
gam0_1 = min(c_Bianchi1, N*off1^2/(4*q1*a10));

x1_0 = x1_s + [0.12*xi1, 0.10*xi2];
lam1_0 = repmat(lam1_s.', N, 1) + [0.22*xi1, 0.20*xi2];
X1_0 = zeros(N, N, 2);
for i = 1:N
    for k = 1:N
        X1_0(i,k,1) = x1_s(k,1) + 0.02*Xi1(k,i);
        X1_0(i,k,2) = x1_s(k,2) + 0.02*Xi2(k,i);
    end
    X1_0(i,i,:) = x1_0(i,:);
end
om1_s = pinv(L10)*g1_tgt; om1_s = om1_s - mean(om1_s,1);
om1_0 = zeros(N,2);

W1_0 = breg_div(x1_s, x1_0, m_x, h_x) + breg_div(repmat(lam1_s.',N,1), lam1_0, m_l1.', h_l1.');
offX1 = X1_0 - permute(repmat(x1_s,1,1,N),[3 1 2]);
for i = 1:N, offX1(i,i,:) = 0; end
W1_0 = W1_0 + 0.5*sum(offX1.^2,'all') + 0.5*sum(om1_s.^2,'all');
r1 = ceil(W1_0*1.20*1e5)/1e5;
R1 = ceil(sqrt(2*r1)*1e5)/1e5;
lt1 = ceil(max(exact_cap(max(abs(x1_s(:,1)-m_x)), h_x, r1), ...
               exact_cap(max(abs(x1_s(:,2)-m_x)), h_x, r1))*100)/100;
lv1 = ceil(max(exact_cap(abs(lam1_s(1)-m_l1(1)), h_l1(1), r1), ...
               exact_cap(abs(lam1_s(2)-m_l1(2)), h_l1(2), r1))*1000)/1000;
LR1 = max(k1c,k2c)*R1;
Mx1 = max(2*k1c*min(12, lam1_s(1)+R1), 2*k2c*min(12, lam1_s(2)+R1));

gam1_hi = 160; gam1_lo = 60;
cert1_hi = certify_rate(N, a10, b10, q1, ell1, off1, j0_1, t0_1, LR1, Mx1, 0, 0, 0, 0, lt1, lv1, 1, gam1_hi, false);
cert1_lo = certify_rate(N, a10, b10, q1, ell1, off1, j0_1, t0_1, LR1, Mx1, 0, 0, 0, 0, lt1, lv1, 1, gam1_lo, false);
hth1 = 1 - ((x1_s - m_x)/h_x).^2;
hph1 = 1 - ((repmat(lam1_s.',N,1) - repmat(m_l1.',N,1))./repmat(h_l1.',N,1)).^2;
sp1_hi = spectral_convex_d2(N, L10, q1, c_net1, lam1_s, x1_s, a1c, k1c, c12, a2c, k2c, c21, hth1, hph1, gam1_hi);
sp1_lo = spectral_convex_d2(N, L10, q1, c_net1, lam1_s, x1_s, a1c, k1c, c12, a2c, k2c, c21, hth1, hph1, gam1_lo);

p1 = struct('N',N,'L',L10,'q',q1,'c_net',c_net1,'x_ref',x1_ref,'x_s',x1_s,'lam_s',lam1_s,'om_s',om1_s, ...
            'a1',a1c,'k1',k1c,'c12',c12,'a2',a2c,'k2',k2c,'c21',c21,'B1',B1c,'B2',B2c, ...
            'm_x',m_x,'h_x',h_x,'m_l',m_l1,'h_l',h_l1);
T1 = 16;
t_grid1 = unique([linspace(0, 0.005, 80), linspace(0.005, 0.08, 100), linspace(0.08, 1.0, 120), linspace(1.0, T1, 451), 8.0]);
opts10 = odeset('RelTol', 2e-9, 'AbsTol', 2e-11, 'MaxStep', 0.01);

sim1_dbpd_hi = sim_convex_dbpd(p1, X1_0, lam1_0, om1_0, gam1_hi, t_grid1, opts10);
sim1_dbpd_lo = sim_convex_dbpd(p1, X1_0, lam1_0, om1_0, gam1_lo, t_grid1, opts10);
sim1_b1      = sim_convex_bianchi1(p1, X1_0, lam1_0, om1_0, gam1_hi, t_grid1, opts10);
sim1_b2_g10  = sim_convex_bianchi2(p1, X1_0, lam1_0, om1_0, 10.0, 1.0, t_grid1, opts10);
sim1_b2_g1   = sim_convex_bianchi2(p1, X1_0, lam1_0, om1_0,  1.0, 1.0, t_grid1, opts10);

% Select the adaptive gain in {1, 10} by the common-state error at 16 s.
if sim1_b2_g10.ecom(end) < sim1_b2_g1.ecom(end)
    sim1_b2 = sim1_b2_g10; b2_gam_i = 10.0;
else
    sim1_b2 = sim1_b2_g1; b2_gam_i = 1.0;
end
idx8 = find(abs(t_grid1 - 8) == min(abs(t_grid1 - 8)), 1);

% The twelve additional starts satisfy W_1(0) = 0.99 r_1.
peak1 = check_13starts_convex(p1, X1_0, lam1_0, om1_0, gam1_hi, r1, cert1_hi.alpha, cert1_hi.c, opts10);
fprintf('  Certified rate %.2f, sampled peak %.4f, adaptive gain %g\n', cert1_hi.alpha, peak1, b2_gam_i);

opts10_tight = odeset('RelTol', 2e-10, 'AbsTol', 2e-12, 'MaxStep', 0.005);
sim1_tight = sim_convex_dbpd(p1, X1_0, lam1_0, om1_0, gam1_hi, [0 8 16], opts10_tight);
rel_diff_1 = abs(sim1_tight.ecom(2) - sim1_dbpd_hi.ecom(idx8))/sim1_tight.ecom(2);
rk4_1 = sim_convex_dbpd_rk4(p1, X1_0, lam1_0, om1_0, gam1_hi, 8.0, 5e-4);

N_list = [10, 30, 50];
scal_data = cell(numel(N_list), 1);
t_scal = unique([linspace(0, 0.05, 40), linspace(0.05, 1.0, 80), linspace(1.0, 12.0, 200)]);
for si = 1:numel(N_list)
    Ns = N_list(si);
    if Ns == 10
        Ls = L10; graph_desc = '4-regular (N=10)';
    elseif Ns == 30
        Ls = circulant_lap(30, [1 5 11]); graph_desc = '6-regular C30(1,5,11)';
    else
        Ls = circulant_lap(50, [1 7 19]); graph_desc = '6-regular C50(1,7,19)';
    end
    evs = sort(eig(Ls));
    t_s0 = tic;
    sc_res = run_convex_scalability(Ns, Ls, gam1_hi, t_scal);
    dt_s = toc(t_s0);
    sc_res.N = Ns; sc_res.n_states = 2*Ns^2 + 4*Ns;
    sc_res.lam2 = evs(2); sc_res.Lnorm = evs(end);
    sc_res.desc = graph_desc; sc_res.wall_s = dt_s;
    scal_data{si} = sc_res;
    fprintf('  N = %d, relative error at 12 s %.3e\n', Ns, sc_res.ecom(end)/sc_res.ecom(1));
end

%% IV-B. Composite nonconvex server frequency regulation
fprintf('IV-B  Server frequency regulation\n');
umin = 1.0; umax = 3.6; m_u = 2.3; h_u = 1.3; pf = 3;
u_s = 2.80 + 0.015*(j10 - 5.5)/4.5;
P_idle = 2.5 + 0.05*(j10 - 5.5);
kap_dvfs = 0.55*(1 + 0.004*(j10 - 5.5));
rho_s = P_idle + kap_dvfs.*(u_s.^pf);
s_gap = 0.36 * mean(rho_s - P_idle);
P_bar = rho_s - s_gap;
w_dvfs = 0.70*(1 + 0.004*(j10 - 5.5));
eta_s = w_dvfs * s_gap;
g2_tgt = 0.005*(j10 - 5.5);
B_dvfs = 0.5*w_dvfs*s_gap^2 - g2_tgt;

% Feasible frequency profiles with an infeasible midpoint.
u_ref_nc = ((P_bar - P_idle)./kap_dvfs).^(1/pf);
best_sc = -inf; best_w = [];
for np = [2 4 6]
    for ul = 1.0:0.1:1.3
        for uh = 1.5:0.1:2.2
            ua_t = u_ref_nc; ub_t = u_ref_nc;
            ua_t(1:2:np) = ul; ua_t(2:2:np) = uh;
            ub_t(1:2:np) = uh; ub_t(2:2:np) = ul;
            um_t = 0.5*(ua_t + ub_t);
            ga_t = sum(0.5*w_dvfs.*(P_idle + kap_dvfs.*(ua_t.^pf) - P_bar).^2 - B_dvfs);
            gb_t = sum(0.5*w_dvfs.*(P_idle + kap_dvfs.*(ub_t.^pf) - P_bar).^2 - B_dvfs);
            gm_t = sum(0.5*w_dvfs.*(P_idle + kap_dvfs.*(um_t.^pf) - P_bar).^2 - B_dvfs);
            if ga_t < -0.5 && gb_t < -0.5 && gm_t > 0.5
                sc = min([-ga_t, -gb_t, gm_t]);
                if sc > best_sc, best_sc = sc; best_w = [np ul uh ga_t gb_t gm_t]; end
            end
        end
    end
end
assert(~isempty(best_w), 'No nonconvexity witness found.');
ga_nc = best_w(4); gb_nc = best_w(5); gm_nc = best_w(6);

e_mid = round(mean(eta_s)*100)/100;
h_e = round(0.75*mean(eta_s)*100)/100;
e_lo = e_mid - h_e; e_hi = e_mid + h_e;
mu_G = floor(min(6*kap_dvfs*e_lo*umin)*100)/100;
g_tilde_slat = sum( -e_lo^2./(2*w_dvfs) - B_dvfs );
assert(g_tilde_slat < -1, 'Uniform Slater margin violated.');

q2 = 220; c_net2 = 2.0; lam2_s = 2.5; m_l2 = 2.5; h_l2 = 2.5;
gam2 = 600; sk_val = 40;
J2_s = eta_s .* (3*kap_dvfs.*(u_s.^2));
t0_2 = floor(min(J2_s.^2)*10)/10;
j0_2 = ceil(max(J2_s)*100)/100;
mu_Phi = min(w_dvfs); l_Phi = max(w_dvfs);
beta_2 = 0.5*mu_G*lam2_s;
deta_2 = lam2_s / l_Phi;

u2_ref = u_s + (c_net2*(L10*u_s) + lam2_s*J2_s)/q2;

sc0 = 0.0020;
u2_0 = u_s + sc0*xi1;
lam2_0 = lam2_s + 2*sc0*xi1;
eta2_0 = eta_s + 2*sc0*xi2;
U2_0 = zeros(N,N);
for i = 1:N
    for k = 1:N, U2_0(i,k) = u_s(k) + 0.3*sc0*Xi1(k,i); end
    U2_0(i,i) = u2_0(i);
end
om2_s = pinv(L10)*g2_tgt; om2_s = om2_s - mean(om2_s);
om2_0 = zeros(N,1);

W2_0 = breg_div(u_s, u2_0, m_u, h_u) + breg_div(lam2_s*ones(N,1), lam2_0, m_l2, h_l2) ...
     + breg_div(eta_s, eta2_0, e_mid, h_e);
offU2 = U2_0 - repmat(u_s.', N, 1); offU2(1:N+1:end) = 0;
W2_0 = W2_0 + 0.5*sum(offU2.^2,'all') + 0.5*sum(om2_s.^2,'all');
r2 = ceil(W2_0*1.10*1e6)/1e6;
R2 = ceil(2*sqrt(r2)*1e5)/1e5;
lt2 = ceil(exact_cap(max(abs(u_s-m_u)), h_u, 2*r2)*1000)/1000;
lv2 = ceil(exact_cap(0, h_l2, 2*r2)*10000)/10000;
lp2 = ceil(exact_cap(max(abs(eta_s-e_mid)), h_e, 2*r2)*1000)/1000;
u_hi2 = min(umax, max(u_s) + R2);
rho_x2 = ceil(max(3*kap_dvfs)*(u_hi2^2)*1000)/1000;
K_lip2 = max(eta_s)*max(6*kap_dvfs)*u_hi2;
LR2 = 0.5*K_lip2*R2;
lam_b2 = min(2*lam2_s, lam2_s + R2);
Mx2 = lam_b2*K_lip2; Meta2 = lam_b2*rho_x2;
Leta2 = (rho_x2 + 1/mu_Phi)*R2;

ell2_0 = q2 + c_net2*b10; off2_0 = c_net2*sqrt(4);
ell2_1 = ell2_0 + sk_val; off2_1 = off2_0 + sk_val;

cert2_0 = certify_rate(N, a10, b10, q2, ell2_0, off2_0, j0_2, t0_2, LR2, Mx2, Meta2, Leta2, beta_2, deta_2, lt2, lv2, lp2, gam2, true);
cert2_1 = certify_rate(N, a10, b10, q2, ell2_1, off2_1, j0_2, t0_2, LR2, Mx2, Meta2, Leta2, beta_2, deta_2, lt2, lv2, lp2, gam2, true);
sp2_0 = spectral_dvfs(N, L10, q2, c_net2, 0, lam2_s, u_s, kap_dvfs, w_dvfs, eta_s, m_u, h_u, e_mid, h_e, gam2);
sp2_1 = spectral_dvfs(N, L10, q2, c_net2, sk_val, lam2_s, u_s, kap_dvfs, w_dvfs, eta_s, m_u, h_u, e_mid, h_e, gam2);

p2 = struct('N',N,'L',L10,'q',q2,'c_net',c_net2,'u_ref',u2_ref,'u_s',u_s,'lam_s',lam2_s,'om_s',om2_s,'eta_s',eta_s, ...
            'P_idle',P_idle,'kap',kap_dvfs,'P_bar',P_bar,'w',w_dvfs,'B',B_dvfs, ...
            'm_u',m_u,'h_u',h_u,'m_l',m_l2,'h_l',h_l2,'m_e',e_mid,'h_e',h_e);
T2 = 12;
t_grid2 = unique([linspace(0, 0.005, 80), linspace(0.005, 0.08, 100), linspace(0.08, 1.0, 120), linspace(1.0, T2, 361), 6.0]);

sim2_0      = sim_dvfs_cdbpd(p2, U2_0, lam2_0, om2_0, eta2_0, gam2, 0,      false, t_grid2, opts10);
sim2_frozen = sim_dvfs_cdbpd(p2, U2_0, lam2_0, om2_0, eta2_0, gam2, 0,      true,  t_grid2, opts10);
sim2_sk     = sim_dvfs_cdbpd(p2, U2_0, lam2_0, om2_0, eta2_0, gam2, sk_val, false, t_grid2, opts10);

sim2_tight = sim_dvfs_cdbpd(p2, U2_0, lam2_0, om2_0, eta2_0, gam2, sk_val, false, [0 6 T2], opts10_tight);
idx6 = find(abs(t_grid2 - 6) == min(abs(t_grid2 - 6)), 1);
fprintf('  Relative difference at 6 s with tighter tolerances %.2e\n', abs(sim2_tight.E(2) - sim2_sk.E(idx6))/sim2_tight.E(2));

[peak2_0, env2_0]   = check_13starts_dvfs(p2, U2_0, lam2_0, om2_0, eta2_0, gam2, 0,      r2, cert2_0.alpha, cert2_0.c, t_grid2, opts10);
[peak2_sk, env2_sk] = check_13starts_dvfs(p2, U2_0, lam2_0, om2_0, eta2_0, gam2, sk_val, r2, cert2_1.alpha, cert2_1.c, t_grid2, opts10);
fprintf('  Certified rates %.2f and %.2f\n', cert2_0.alpha, cert2_1.alpha);

roa = run_40start_roa_dvfs(p2, gam2, sk_val, r2, t_grid2);
fprintf('  Maximum decision error at 12 s over 40 starts %.3e\n', max(roa.final_err));

%% IV-C. Global vGNE recovery beyond a nonglobal KKT branch
fprintf('IV-C  Four-player game\n');
A4 = [0 1 0 1; 1 0 1 0; 0 1 0 1; 1 0 1 0];
L4 = diag(sum(A4,2)) - A4;
x_out = [1.32; 1.42; 1.50; 1.36];
x_in  = [0.74; 0.82; 0.88; 0.78];
x_kkt = -x_in;
w4    = [8; 9; 8.5; 9.5];
ac4   = 0.5*(x_out.^2 + x_in.^2);
zeta4 = 0.5*(x_out.^2 - x_in.^2);
B4    = 0.5*w4.*(zeta4.^2);
x_sum = x_out + x_in;
q4    = (2*w4.*zeta4.*(9*x_in - 3*x_out) - L4*x_sum)./x_sum;
xref4 = x_out + (L4*x_out + 6*w4.*zeta4.*x_out)./q4;
lam4_s = 3.0; eta4_s = w4.*zeta4;

x4_0 = x_kkt + [0.05; -0.04; 0.04; -0.05];
lam4_0 = [8.80; 8.55; 8.75; 8.60];
om4_0 = zeros(4,1);
eta4_0 = [4.0; 5.0; 5.5; 4.8];
D_init = 0.004*[0 5 -4 3; -5 0 4 -3; 3 -4 0 5; -3 4 -5 0];
% Row i contains the estimates held by player i.
X4_0 = (x4_0*ones(1,4) + D_init).';
for i = 1:4, X4_0(i,i) = x4_0(i); end

p4 = struct('N',4,'L',L4,'q',q4,'xref',xref4,'w',w4,'ac',ac4,'B',B4,'x_s',x_out,'x_kkt',x_kkt, ...
            'lam_s',lam4_s,'eta_s',eta4_s,'m_x',0,'h_x',2.5,'m_l',6,'h_l',6,'m_e',6,'h_e',5,'gam',25);
T4 = 80;
t_grid4 = unique([linspace(0, 0.05, 160), linspace(0.05, 0.30, 120), linspace(0.30, 2.0, 140), linspace(2.0, T4, 300)]);
opts4 = odeset('RelTol', 2e-10, 'AbsTol', 2e-12, 'MaxStep', 0.02);

sim4_c = sim_four_cdbpd(p4, X4_0, lam4_0, om4_0, eta4_0, t_grid4, opts4);
sim4_d = sim_four_direct(p4, X4_0, lam4_0, om4_0, t_grid4, opts4);

tau_s = 0.002; K_s = 2500;
sim4_sc = sim_four_scarabaggio(p4, x4_0, tau_s, K_s);

rk4_4 = sim_four_cdbpd_rk4(p4, X4_0, lam4_0, om4_0, eta4_0, 5.0, 2e-4);

fprintf('  Terminal unilateral gains (C-DBPD, DBPD, projection) %.3e, %.3e, %.3e\n', ...
    sim4_c.gbr(end), sim4_d.gbr(end), sim4_sc.gbr(end));

save(fullfile(out_dir, 'simulation_results.mat'), ...
    'E10','L10','a10','b10','p1','t_grid1','sim1_dbpd_hi','sim1_dbpd_lo','sim1_b1','sim1_b2','b2_gam_i', ...
    'cert1_hi','cert1_lo','sp1_hi','sp1_lo','peak1','W1_0','r1','R1','lt1','lv1','j0_1','t0_1','LR1','Mx1','c_Bianchi1','gam0_1','g_slat1','rel_diff_1','rk4_1', ...
    'scal_data','t_scal', ...
    'p2','t_grid2','sim2_0','sim2_frozen','sim2_sk','cert2_0','cert2_1','sp2_0','sp2_1','peak2_0','peak2_sk','env2_0','env2_sk', ...
    'W2_0','r2','R2','lt2','lv2','lp2','j0_2','t0_2','LR2','Mx2','Meta2','Leta2','beta_2','deta_2','mu_G','e_lo','e_hi','best_w','ga_nc','gb_nc','gm_nc','g_tilde_slat','sk_val','roa', ...
    'p4','t_grid4','sim4_c','sim4_d','sim4_sc','rk4_4','tau_s','K_s');

% Table II retains the unrounded diagnostics and spectral ratios.
T_tab2 = table( ...
    ["mu_x"; "l_o"; "W_j(0)"; "r_j"; "gamma"; "delta"; "kappa"; "theta"; "gain_threshold"; "lambda_min"; "prefactor_c"; "alpha_certified"; "spectral_bound"; "ratio_spec_to_cert"; "peak_13starts"], ...
    [q1; off1; W1_0; r1; gam1_hi; cert1_hi.delta; cert1_hi.kappa; cert1_hi.theta; cert1_hi.gain_th; cert1_hi.lmin; cert1_hi.c; cert1_hi.alpha; sp1_hi; sp1_hi/cert1_hi.alpha; peak1], ...
    [q2; off2_0; W2_0; r2; gam2; cert2_0.delta; cert2_0.kappa; cert2_0.theta; cert2_0.gain_th; cert2_0.lmin; cert2_0.c; cert2_0.alpha; sp2_0; sp2_0/cert2_0.alpha; peak2_0], ...
    [q2; off2_1; W2_0; r2; gam2; cert2_1.delta; cert2_1.kappa; cert2_1.theta; cert2_1.gain_th; cert2_1.lmin; cert2_1.c; cert2_1.alpha; sp2_1; sp2_1/cert2_1.alpha; peak2_sk], ...
    'VariableNames', {'Quantity','DBPD_MEC_d2','CDBPD_DVFS_skew0','CDBPD_DVFS_skew40'});
writetable(T_tab2, fullfile(out_dir, 'table_II.csv'));

T_scal = table([scal_data{1}.N; scal_data{2}.N; scal_data{3}.N], ...
               [scal_data{1}.n_states; scal_data{2}.n_states; scal_data{3}.n_states], ...
               [scal_data{1}.lam2; scal_data{2}.lam2; scal_data{3}.lam2], ...
               [scal_data{1}.Lnorm; scal_data{2}.Lnorm; scal_data{3}.Lnorm], ...
               [scal_data{1}.ecom(end)/scal_data{1}.ecom(1); scal_data{2}.ecom(end)/scal_data{2}.ecom(1); scal_data{3}.ecom(end)/scal_data{3}.ecom(1)], ...
               [scal_data{1}.gnorm(end); scal_data{2}.gnorm(end); scal_data{3}.gnorm(end)], ...
               [scal_data{1}.fit_rate; scal_data{2}.fit_rate; scal_data{3}.fit_rate], ...
               'VariableNames', {'N','States','lambda2','L_norm','RelErr_12s','gNorm_12s','FitRate'});
writetable(T_scal, fullfile(out_dir, 'scalability_summary.csv'));

T_roa = table((1:40).', roa.W20, roa.W20_ratio, roa.g0, roa.final_err, roa.final_ec, roa.final_g, ...
    'VariableNames', {'StartIdx','W2_0','W2_0_over_r2','g_0','FinalErr_12s','FinalEc_12s','FinalG_12s'});
writetable(T_roa, fullfile(out_dir, 'roa_40starts.csv'));

fprintf('Simulation time %.1f s\n', toc(t_start));
end

function [xi1, xi2, Xi1, Xi2] = det_seeds(N)
j = (1:N).';
xi1 = sin(j*sqrt(2)) + 0.25*cos(j*sqrt(7)); xi1 = (xi1-mean(xi1))/max(abs(xi1-mean(xi1)));
xi2 = cos(j*sqrt(3)) - 0.20*sin(j*sqrt(5)); xi2 = (xi2-mean(xi2))/max(abs(xi2-mean(xi2)));
Xi1 = sin(j.'*sqrt(3) + j*sqrt(5)); Xi1 = Xi1/max(abs(Xi1),[],'all');
Xi2 = cos(j.'*sqrt(5) - j*sqrt(2)); Xi2 = Xi2/max(abs(Xi2),[],'all');
end

function L = circulant_lap(N, steps)
A = zeros(N);
for s = steps
    for i = 1:N
        j1 = mod(i - 1 + s, N) + 1;
        j2 = mod(i - 1 - s, N) + 1;
        A(i, j1) = 1; A(i, j2) = 1;
    end
end
L = diag(sum(A,2)) - A;
end

function d = breg_div(u_star, u, m0, h0)
t = (u_star - m0 + h0)./(2*h0); q = (u - m0 + h0)./(2*h0);
d = sum(h0.^2 .* (t.*log(t./q) + (1-t).*log((1-t)./(1-q))), 'all');
end

function cap = exact_cap(max_dev, h, level)
lo = 1/(1 - (max_dev/h)^2) + 1e-9; hi = 1e4;
for it = 1:65
    mid = 0.5*(lo+hi); b = h*sqrt(1 - 1/mid);
    if b <= max_dev, lo = mid; continue; end
    t = (max_dev + h)/(2*h); q = (b + h)/(2*h);
    if h^2*(t*log(t/q) + (1-t)*log((1-t)/(1-q))) > level, hi = mid; else, lo = mid; end
end
cap = hi;
end

function res = certify_rate(N, a, b, mu_x, ell, off, j0, t0, LR, Mx, Meta, Leta, beta, deta, lt, lv, lp, gam, is_nc)
% Search over Lyapunov weights for a fixed consensus gain.
best_a = 0; best_d = 0; best_k = 0;
dim = 4 + double(is_nc);
I = eye(dim); x=I(:,1); v=I(:,2); q=I(:,3); w=I(:,4);
if is_nc, eta = I(:,5); else, eta = zeros(dim,1); end
sp = @(s,t) (s*t'+t*s')/2; sq = @(s) s*s';
ro = sqrt(N-1)*x + sqrt(N)*v; z = lt*x + sqrt(N-1)*ro;
Lx = j0 + LR; h = Lx*x + Leta*eta; f = (ell+Mx)*x + sqrt(N)*off*v + Meta*eta;
epsv = 1 - 1/lv;
th_lim = 0.99; if is_nc, th_lim = 0.328; end

for delta = logspace(-5, -1, 70)
    for ratio = linspace(0.05, 0.95, 28)*(t0/lv)
        kappa = delta*ratio;
        theta = hypot(delta*j0*sqrt(N-1+lt^2), kappa*lv/a);
        if theta >= th_lim, continue; end
        [G, H] = build_GH(N,a,b,mu_x,off,j0,t0,LR,Leta,beta,deta,lt,lv,lp,gam,is_nc,delta,kappa,x,v,q,w,eta,ro,z,h,f,epsv,sp,sq);
        [~, pH] = chol(H); if pH ~= 0, continue; end
        al = min(eig(G, H));
        if al > best_a, best_a = al; best_d = delta; best_k = kappa; end
    end
end
for delta = linspace(0.8*best_d, 1.2*best_d, 41)
    for kappa = linspace(0.85*best_k, 1.15*best_k, 41)
        theta = hypot(delta*j0*sqrt(N-1+lt^2), kappa*lv/a);
        if theta >= th_lim, continue; end
        [G, H] = build_GH(N,a,b,mu_x,off,j0,t0,LR,Leta,beta,deta,lt,lv,lp,gam,is_nc,delta,kappa,x,v,q,w,eta,ro,z,h,f,epsv,sp,sq);
        [~, pH] = chol(H); if pH ~= 0, continue; end
        al = min(eig(G, H));
        if al > best_a, best_a = al; best_d = delta; best_k = kappa; end
    end
end
% Recheck the rounded weights and rate using Cholesky factors.
best_d = round(best_d, 5); best_k = round(best_k, 3);
alpha_cert = floor(best_a*100)/100;
[G, H] = build_GH(N,a,b,mu_x,off,j0,t0,LR,Leta,beta,deta,lt,lv,lp,gam,is_nc,best_d,best_k,x,v,q,w,eta,ro,z,h,f,epsv,sp,sq);
while min(eig(G - alpha_cert*H)) <= 1e-4 && alpha_cert > 0.01
    alpha_cert = alpha_cert - 0.01;
end
B = G - alpha_cert*H;
[~, pB] = chol(B); assert(pB == 0, 'Cholesky certification failed.');
lmin = min(eig(B));
rem = [1, 3:dim]; Aa = B(rem,rem); ba = B(rem,2);
[~, pA] = chol(Aa); assert(pA == 0, 'The leading block is not positive definite.');
gain_th = gam + (ba'*(Aa\ba) - B(2,2))/a;
theta = hypot(best_d*j0*sqrt(N-1+lt^2), best_k*lv/a);
lbar = max([lt, lv, lp, 1]);
c_pref = sqrt((1 + theta)*lbar / (1 - theta));
res = struct('alpha',alpha_cert,'alpha_raw',best_a,'delta',best_d,'kappa',best_k, ...
             'theta',theta,'c',c_pref,'gain_th',gain_th,'lmin',lmin);
end

function [G, H] = build_GH(N,a,b,mu_x,off,j0,t0,LR,Leta,beta,deta,lt,lv,lp,gam,is_nc,delta,kappa,x,v,q,w,eta,ro,z,h,f,epsv,sp,sq)
joint = j0*(max(abs(kappa./[a b] - delta*N*[a b])) + delta*b*(N*epsv + lt - 1)) + kappa*LR/a;
G = (mu_x+beta)*sq(x) + gam*a*sq(v) - sqrt(N)*off*sp(x,v) ...
    + delta*(t0*sq(q) - j0*(sp(z,h) + sp(q,f))) ...
    + kappa*(sq(w) - lv*sq(q)) ...
    - sp(w, joint*x + delta*j0*b*sqrt(N*(N-1))*v);
H = sq(ro) + lt*sq(x) + lv*sq(q) + sq(w) + 2*sp(q, delta*j0*z + kappa*lv/a*w);
if is_nc
    G = G + deta*sq(eta) - 2*Leta*sp(q,eta) - sp(w, kappa*Leta/a*eta);
    H = H + lp*sq(eta);
end
end

function out = sim_convex_dbpd(p, X0, lam0, om0, gam, t_grid, opts)
N = p.N;
z0 = X0;
for i = 1:N, z0(i,i,:) = p.h_x*atanh((squeeze(X0(i,i,:)) - p.m_x)/p.h_x); end
nu0 = zeros(N,2);
for m = 1:2, nu0(:,m) = p.h_l(m)*atanh((lam0(:,m) - p.m_l(m))/p.h_l(m)); end
y0 = [z0(:); nu0(:); om0(:)];
[t, Y] = ode15s(@(t,y) rhs_convex_dbpd(y, p, gam), t_grid, y0, opts);
out = extract_convex_metrics(t, Y, p, true);
end

function dy = rhs_convex_dbpd(y, p, gam)
N = p.N; nX = N*N*2; nL = N*2;
Z = reshape(y(1:nX), N, N, 2);
nu = reshape(y(nX+1:nX+nL), N, 2);
om = reshape(y(nX+nL+1:end), N, 2);
X = Z;
x = zeros(N,2);
for i = 1:N
    xi = p.m_x + p.h_x*tanh(squeeze(Z(i,i,:))/p.h_x);
    X(i,i,:) = xi; x(i,:) = xi.';
end
lam = zeros(N,2);
for m = 1:2, lam(:,m) = p.m_l(m) + p.h_l(m)*tanh(nu(:,m)/p.h_l(m)); end

dZ = zeros(N,N,2);
for m = 1:2, dZ(:,:,m) = -gam*(p.L * X(:,:,m)); end

gval = [p.a1*x(:,1) + p.k1*x(:,1).^2 + p.c12*x(:,2) - p.B1, ...
        p.c21*x(:,1) + p.a2*x(:,2) + p.k2*x(:,2).^2 - p.B2];
for i = 1:N
    nbrs = find(p.L(i,:) < 0);
    sum_diff = zeros(1,2);
    for jj = nbrs, sum_diff = sum_diff + (x(i,:) - squeeze(X(i,jj,:)).'); end
    Fi = p.q*(x(i,:) - p.x_ref(i,:)) + p.c_net*sum_diff;
    Ji = [p.a1 + 2*p.k1*x(i,1), p.c12; p.c21, p.a2 + 2*p.k2*x(i,2)];
    own = Fi.' + Ji.'*lam(i,:).';
    dZ(i,i,1) = dZ(i,i,1) - own(1);
    dZ(i,i,2) = dZ(i,i,2) - own(2);
end
dnu = gval - p.L*om;
dom = p.L*lam;
dy = [dZ(:); dnu(:); dom(:)];
end

function out = sim_convex_bianchi1(p, X0, lam0, om0, gam, t_grid, opts)
% Bianchi and Grammatico (2021), Algorithm 1.
y0 = [X0(:); lam0(:); om0(:)];
[t, Y] = ode15s(@(t,y) rhs_convex_b1(y, p, gam), t_grid, y0, opts);
out = extract_convex_metrics(t, Y, p, false);
end

function dy = rhs_convex_b1(y, p, gam)
N = p.N; nX = N*N*2; nL = N*2;
X = reshape(y(1:nX), N, N, 2);
lam = reshape(y(nX+1:nX+nL), N, 2);
om = reshape(y(nX+nL+1:end), N, 2);
x = zeros(N,2);
for i = 1:N, x(i,:) = squeeze(X(i,i,:)).'; end
dX = zeros(N,N,2);
for m = 1:2, dX(:,:,m) = -gam*(p.L * X(:,:,m)); end
gval = [p.a1*x(:,1) + p.k1*x(:,1).^2 + p.c12*x(:,2) - p.B1, ...
        p.c21*x(:,1) + p.a2*x(:,2) + p.k2*x(:,2).^2 - p.B2];
lo_x = p.m_x - p.h_x; hi_x = p.m_x + p.h_x;
for i = 1:N
    nbrs = find(p.L(i,:) < 0);
    sum_diff = zeros(1,2);
    for jj = nbrs, sum_diff = sum_diff + (x(i,:) - squeeze(X(i,jj,:)).'); end
    Fi = p.q*(x(i,:) - p.x_ref(i,:)) + p.c_net*sum_diff;
    Ji = [p.a1 + 2*p.k1*x(i,1), p.c12; p.c21, p.a2 + 2*p.k2*x(i,2)];
    own = Fi.' + Ji.'*lam(i,:).';
    for m = 1:2
        v = dX(i,i,m) - own(m);
        if (x(i,m) <= lo_x && v < 0) || (x(i,m) >= hi_x && v > 0), v = 0; end
        dX(i,i,m) = v;
    end
end
dlam = gval - om - p.L*lam;
dlam(lam <= 0 & dlam < 0) = 0;
dom = p.L*lam;
dy = [dX(:); dlam(:); dom(:)];
end

function out = sim_convex_bianchi2(p, X0, lam0, om0, gam_i, k0_val, t_grid, opts)
% Bianchi and Grammatico (2021), Algorithm 2.
N = p.N;
k0 = k0_val*ones(N,1);
y0 = [X0(:); lam0(:); om0(:); k0];
[t, Y] = ode15s(@(t,y) rhs_convex_b2(y, p, gam_i), t_grid, y0, opts);
out = extract_convex_metrics(t, Y(:, 1:end-N), p, false);
out.k_end = Y(end, end-N+1:end).';
end

function dy = rhs_convex_b2(y, p, gam_i)
N = p.N; nX = N*N*2; nL = N*2; nW = N*2;
X = reshape(y(1:nX), N, N, 2);
lam = reshape(y(nX+1:nX+nL), N, 2);
om = reshape(y(nX+nL+1:nX+nL+nW), N, 2);
kv = y(nX+nL+nW+1:end);
x = zeros(N,2);
for i = 1:N, x(i,:) = squeeze(X(i,i,:)).'; end

rho = zeros(N,N,2); dX = zeros(N,N,2);
for m = 1:2
    rho(:,:,m) = p.L * X(:,:,m);
    dX(:,:,m) = -p.L * (kv .* rho(:,:,m));
end
dk = gam_i * sum(rho.^2, [2 3]);

gval = [p.a1*x(:,1) + p.k1*x(:,1).^2 + p.c12*x(:,2) - p.B1, ...
        p.c21*x(:,1) + p.a2*x(:,2) + p.k2*x(:,2).^2 - p.B2];
lo_x = p.m_x - p.h_x; hi_x = p.m_x + p.h_x;
for i = 1:N
    nbrs = find(p.L(i,:) < 0);
    sum_diff = zeros(1,2);
    for jj = nbrs, sum_diff = sum_diff + (x(i,:) - squeeze(X(i,jj,:)).'); end
    Fi = p.q*(x(i,:) - p.x_ref(i,:)) + p.c_net*sum_diff;
    Ji = [p.a1 + 2*p.k1*x(i,1), p.c12; p.c21, p.a2 + 2*p.k2*x(i,2)];
    own = Fi.' + Ji.'*lam(i,:).';
    for m = 1:2
        v = dX(i,i,m) - own(m);
        if (x(i,m) <= lo_x && v < 0) || (x(i,m) >= hi_x && v > 0), v = 0; end
        dX(i,i,m) = v;
    end
end
dlam = gval - om - p.L*lam;
dlam(lam <= 0 & dlam < 0) = 0;
dom = p.L*lam;
dy = [dX(:); dlam(:); dom(:); dk];
end

function out = extract_convex_metrics(t, Y, p, is_mirror)
N = p.N; nX = N*N*2; nL = N*2; nt = numel(t);
ex = zeros(nt,1); eX = zeros(nt,1); elam = zeros(nt,1); eom = zeros(nt,1);
ecom = zeros(nt,1); Efull = zeros(nt,1); g1 = zeros(nt,1); g2 = zeros(nt,1);
lam_tr = zeros(nt, N, 2); om_sum = zeros(nt, 2);
Xstar = permute(repmat(p.x_s,1,1,N),[3 1 2]);
Lstar = repmat(p.lam_s.', N, 1);
for ti = 1:nt
    y = Y(ti,:).';
    Z = reshape(y(1:nX), N, N, 2);
    nu = reshape(y(nX+1:nX+nL), N, 2);
    om = reshape(y(nX+nL+1:end), N, 2);
    X = Z; x = zeros(N,2);
    if is_mirror
        for i = 1:N
            xi = p.m_x + p.h_x*tanh(squeeze(Z(i,i,:))/p.h_x);
            X(i,i,:) = xi; x(i,:) = xi.';
        end
        lam = zeros(N,2);
        for m = 1:2, lam(:,m) = p.m_l(m) + p.h_l(m)*tanh(nu(:,m)/p.h_l(m)); end
    else
        for i = 1:N, x(i,:) = squeeze(X(i,i,:)).'; end
        lam = nu;
    end
    ex(ti) = norm(x(:) - p.x_s(:));
    Xbar = permute(repmat(x,1,1,N),[3 1 2]);
    eX(ti) = norm(X(:) - Xbar(:));
    elam(ti) = norm(lam(:) - Lstar(:));
    eom(ti) = norm(om(:) - p.om_s(:));
    ecom(ti) = ex(ti) + eX(ti) + elam(ti);
    Efull(ti) = norm([X(:) - Xstar(:); lam(:) - Lstar(:); om(:) - p.om_s(:)]);
    g1(ti) = sum(p.a1*x(:,1) + p.k1*x(:,1).^2 + p.c12*x(:,2) - p.B1);
    g2(ti) = sum(p.c21*x(:,1) + p.a2*x(:,2) + p.k2*x(:,2).^2 - p.B2);
    lam_tr(ti,:,:) = lam;
    om_sum(ti,:) = sum(om, 1);
end
out = struct('t',t,'ex',ex,'eX',eX,'elam',elam,'eom',eom,'ecom',ecom,'E',Efull, ...
             'g1',g1,'g2',g2,'gnorm',hypot(g1,g2),'lam_tr',lam_tr,'om_sum',om_sum);
end

function rk = sim_convex_dbpd_rk4(p, X0, lam0, om0, gam, T, h)
N = p.N; z0 = X0;
for i = 1:N, z0(i,i,:) = p.h_x*atanh((squeeze(X0(i,i,:)) - p.m_x)/p.h_x); end
nu0 = zeros(N,2);
for m = 1:2, nu0(:,m) = p.h_l(m)*atanh((lam0(:,m) - p.m_l(m))/p.h_l(m)); end
y = [z0(:); nu0(:); om0(:)];
nsteps = round(T/h);
for k = 1:nsteps
    k1 = rhs_convex_dbpd(y, p, gam);
    k2 = rhs_convex_dbpd(y + 0.5*h*k1, p, gam);
    k3 = rhs_convex_dbpd(y + 0.5*h*k2, p, gam);
    k4 = rhs_convex_dbpd(y + h*k3, p, gam);
    y = y + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
end
res = extract_convex_metrics(T, y.', p, true);
rk = struct('ecom_end', res.ecom(end), 'gnorm_end', res.gnorm(end));
end

function peak = check_13starts_convex(p, X0, lam0, om0, gam, r1, alpha, c_pref, opts)
N = p.N;
t_chk = unique([linspace(0, 0.2, 40), linspace(0.2, 8.0, 140)]);
s0 = sim_convex_dbpd(p, X0, lam0, om0, gam, t_chk, opts);
peak = max(s0.E ./ (c_pref*exp(-alpha*t_chk.').*s0.E(1)));

[V, D] = eig(p.L); [~, idx] = sort(diag(D)); v_slow = V(:, idx(2)); v_fast = V(:, idx(end));
Xstar = permute(repmat(p.x_s,1,1,N),[3 1 2]); Lstar = repmat(p.lam_s.', N, 1);
for d_i = 1:12
    dX = zeros(N,N,2); dL = zeros(N,2); dW = zeros(N,2);
    switch d_i
        case 1, dX = permute(repmat([v_slow, zeros(N,1)],1,1,N),[3 1 2]);
        case 2, dX = permute(repmat([zeros(N,1), v_slow],1,1,N),[3 1 2]);
        case 3, dL = [v_slow, zeros(N,1)];
        case 4, dL = [zeros(N,1), v_slow];
        case 5, dW = [v_slow, zeros(N,1)];
        case 6, dW = [zeros(N,1), v_slow];
        case 7, dL = ones(N,2);
        case 8, dL = [ones(N,1), -ones(N,1)];
        case 9, dX(:,:,1) = v_slow*v_slow.'; dX(:,:,2) = v_fast*v_slow.';
        case 10, dW = [v_fast, -v_slow]; dL = [v_slow, v_fast];
        case 11, for i=1:N, dX(i,i,:)=[sin(i);cos(i)]; end; dW=[v_slow, v_slow];
        case 12, dX(:,:,1) = sin((1:N).'*1.1 + (1:N)*0.7); dL = [v_slow,-v_slow]; dW = [-v_slow,v_slow];
    end
    dW = dW - mean(dW,1);
    s_lo = 0; s_hi = 1.0;
    while eval_W1(p, Xstar + s_hi*dX, Lstar + s_hi*dL, p.om_s + s_hi*dW) < 0.99*r1
        s_hi = s_hi*1.5;
    end
    for it = 1:40
        sm = 0.5*(s_lo + s_hi);
        if eval_W1(p, Xstar + sm*dX, Lstar + sm*dL, p.om_s + sm*dW) > 0.99*r1, s_hi = sm; else, s_lo = sm; end
    end
    sm = s_lo;
    si = sim_convex_dbpd(p, Xstar + sm*dX, Lstar + sm*dL, p.om_s + sm*dW, gam, t_chk, opts);
    peak = max(peak, max(si.E ./ (c_pref*exp(-alpha*t_chk.').*si.E(1))));
end
end

function W = eval_W1(p, X, lam, om)
N = p.N; x = zeros(N,2);
for i = 1:N, x(i,:) = squeeze(X(i,i,:)).'; end
if any(abs(x - p.m_x) >= 0.999*p.h_x, 'all') || any(abs(lam - p.m_l.') >= 0.999*p.h_l.', 'all')
    W = inf; return;
end
W = breg_div(p.x_s, x, p.m_x, p.h_x) + breg_div(repmat(p.lam_s.',N,1), lam, p.m_l.', p.h_l.');
offX = X - permute(repmat(p.x_s,1,1,N),[3 1 2]);
for i = 1:N, offX(i,i,:) = 0; end
W = W + 0.5*sum(offX.^2,'all') + 0.5*sum((om - p.om_s).^2,'all');
end

function res = run_convex_scalability(N, L, gam, t_scal)
j = (1:N).';
[xi1, xi2, Xi1, Xi2] = det_seeds(N);
m_x = 2.0; h_x = 1.6; q = 150; c_net = 3.0;
lam_s = [6.0; 5.4]; m_l = [6.0; 6.0]; h_l = [6.0; 6.0];
x_s = [1.85 + 0.20*(j - (N+1)/2)/max(1,(N-1)/2),  1.95 + 0.18*cos(2*pi*(j-1)/N)];
a1c = 24; k1c = 2.5; c12 = 2.0; a2c = 22; k2c = 2.2; c21 = 1.8;
g_tgt = [0.16*(j - (N+1)/2)/(N/10), -0.14*(j - (N+1)/2)/(N/10)];
B1 = a1c*x_s(:,1) + k1c*x_s(:,1).^2 + c12*x_s(:,2) - g_tgt(:,1);
B2 = c21*x_s(:,1) + a2c*x_s(:,2) + k2c*x_s(:,2).^2 - g_tgt(:,2);
x_ref = zeros(N,2);
for i = 1:N
    Ji = [a1c + 2*k1c*x_s(i,1), c12; c21, a2c + 2*k2c*x_s(i,2)];
    x_ref(i,:) = x_s(i,:) + (c_net*(L(i,:)*x_s) + (Ji.'*lam_s).')/q;
end
x0 = x_s + [0.12*xi1, 0.10*xi2];
lam0 = repmat(lam_s.', N, 1) + [0.22*xi1, 0.20*xi2];
X0 = zeros(N,N,2);
for i = 1:N
    for k = 1:N
        X0(i,k,1) = x_s(k,1) + 0.02*Xi1(k,i);
        X0(i,k,2) = x_s(k,2) + 0.02*Xi2(k,i);
    end
    X0(i,i,:) = x0(i,:);
end
om0 = zeros(N,2);
z0 = X0;
for i = 1:N, z0(i,i,:) = h_x*atanh((squeeze(X0(i,i,:)) - m_x)/h_x); end
nu0 = zeros(N,2);
for m = 1:2, nu0(:,m) = h_l(m)*atanh((lam0(:,m) - m_l(m))/h_l(m)); end
y0 = [z0(:); nu0(:); om0(:)];

Lsp = sparse(L);
% Jacobian sparsity for ode15s, with X(i,j,m) stored in column-major order.
nX = 2*N*N; nL = 2*N; nTot = nX + 2*nL;
[ri, ci] = find(Lsp ~= 0);
nzL = numel(ri);
nEntries = (2*N + 4)*nzL + 12*N + 2*nnz(Lsp < 0);
rows = zeros(nEntries,1);
cols = zeros(nEntries,1);
pos = 0;
for m = 1:2
    offm = (m-1)*N*N;
    for k = 1:N
        offk = offm + (k-1)*N;
        idx = pos + (1:nzL);
        rows(idx) = offk + ri;
        cols(idx) = offk + ci;
        pos = pos + nzL;
    end
end
for i = 1:N
    nbrs = find(L(i,:) < 0);
    for m = 1:2
        r_ii = i + (i-1)*N + (m-1)*N*N;
        for mp = 1:2
            rows(pos+(1:2)) = r_ii;
            cols(pos+(1:2)) = [i + (i-1)*N + (mp-1)*N*N; nX + i + (mp-1)*N];
            pos = pos + 2;
        end
        for jj = nbrs
            pos = pos + 1;
            rows(pos) = r_ii;
            cols(pos) = i + (jj-1)*N + (m-1)*N*N;
        end
    end
    for m = 1:2
        r_nu = nX + i + (m-1)*N;
        rows(pos+(1:2)) = r_nu;
        cols(pos+(1:2)) = [i + (i-1)*N; i + (i-1)*N + N*N];
        pos = pos + 2;
    end
end
for m = 1:2
    idx = pos + (1:2*nzL);
    rows(idx) = [nX + (m-1)*N + ri; nX + nL + (m-1)*N + ri];
    cols(idx) = [nX + nL + (m-1)*N + ci; nX + (m-1)*N + ci];
    pos = pos + 2*nzL;
end
assert(pos == nEntries);
Jpat = sparse(rows, cols, 1, nTot, nTot);

p_sc = struct('N',N,'L',Lsp,'q',q,'c_net',c_net,'x_ref',x_ref,'x_s',x_s,'lam_s',lam_s, ...
              'a1',a1c,'k1',k1c,'c12',c12,'a2',a2c,'k2',k2c,'c21',c21,'B1',B1,'B2',B2, ...
              'm_x',m_x,'h_x',h_x,'m_l',m_l,'h_l',h_l,'deg',full(diag(Lsp)));
opts_sc = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'JPattern', Jpat);
[t, Y] = ode15s(@(t,y) rhs_scal_fast(y, p_sc, gam), t_scal, y0, opts_sc);

nt = numel(t); ecom = zeros(nt,1); gnorm = zeros(nt,1);
Lstar = repmat(lam_s.', N, 1);
diag_idx = (1:N).' + ((1:N).' - 1)*N;
for ti = 1:nt
    y = Y(ti,:).';
    Z1 = reshape(y(1:N*N), N, N);
    Z2 = reshape(y(N*N+1:2*N*N), N, N);
    nu = reshape(y(nX+1:nX+nL), N, 2);
    X1 = Z1; X2 = Z2;
    x1 = m_x + h_x*tanh(Z1(diag_idx)/h_x);
    x2 = m_x + h_x*tanh(Z2(diag_idx)/h_x);
    X1(diag_idx) = x1; X2(diag_idx) = x2;
    lam = [m_l(1) + h_l(1)*tanh(nu(:,1)/h_l(1)), m_l(2) + h_l(2)*tanh(nu(:,2)/h_l(2))];
    ex = hypot(norm(x1 - x_s(:,1)), norm(x2 - x_s(:,2)));
    eX = hypot(norm(X1 - repmat(x1.',N,1), 'fro'), norm(X2 - repmat(x2.',N,1), 'fro'));
    el = norm(lam - Lstar, 'fro');
    ecom(ti) = ex + eX + el;
    g1s = sum(a1c*x1 + k1c*x1.^2 + c12*x2 - B1);
    g2s = sum(c21*x1 + a2c*x2 + k2c*x2.^2 - B2);
    gnorm(ti) = hypot(g1s, g2s);
end
mask = (t >= 3.0) & (t <= 10.0) & (ecom > 1e-11);
pp = polyfit(t(mask), log(ecom(mask)/ecom(1)), 1);
res = struct('t',t,'ecom',ecom,'gnorm',gnorm,'fit_rate',-pp(1));
end

function dy = rhs_scal_fast(y, p, gam)
N = p.N; nX = 2*N*N; nL = 2*N;
Z1 = reshape(y(1:N*N), N, N);
Z2 = reshape(y(N*N+1:2*N*N), N, N);
nu = reshape(y(nX+1:nX+nL), N, 2);
om = reshape(y(nX+nL+1:end), N, 2);
diag_idx = (1:N).' + ((1:N).' - 1)*N;
X1 = Z1; X2 = Z2;
x1 = p.m_x + p.h_x*tanh(Z1(diag_idx)/p.h_x);
x2 = p.m_x + p.h_x*tanh(Z2(diag_idx)/p.h_x);
X1(diag_idx) = x1; X2(diag_idx) = x2;
lam1 = p.m_l(1) + p.h_l(1)*tanh(nu(:,1)/p.h_l(1));
lam2 = p.m_l(2) + p.h_l(2)*tanh(nu(:,2)/p.h_l(2));

dZ1 = -gam*(p.L * X1);
dZ2 = -gam*(p.L * X2);

sum_diff1 = sum(p.L .* X1, 2);
sum_diff2 = sum(p.L .* X2, 2);
F1 = p.q*(x1 - p.x_ref(:,1)) + p.c_net*sum_diff1 + (p.a1 + 2*p.k1*x1).*lam1 + p.c21*lam2;
F2 = p.q*(x2 - p.x_ref(:,2)) + p.c_net*sum_diff2 + p.c12*lam1 + (p.a2 + 2*p.k2*x2).*lam2;
dZ1(diag_idx) = dZ1(diag_idx) - F1;
dZ2(diag_idx) = dZ2(diag_idx) - F2;

g1 = p.a1*x1 + p.k1*x1.^2 + p.c12*x2 - p.B1;
g2 = p.c21*x1 + p.a2*x2 + p.k2*x2.^2 - p.B2;
dnu = [g1, g2] - p.L*om;
dom = p.L*[lam1, lam2];
dy = [dZ1(:); dZ2(:); dnu(:); dom(:)];
end

function out = sim_dvfs_cdbpd(p, U0, lam0, om0, eta0, gam, sk, freeze_eta, t_grid, opts)
N = p.N;
z0 = U0;
for i = 1:N, z0(i,i) = p.h_u*atanh((U0(i,i) - p.m_u)/p.h_u); end
nu0 = p.h_l*atanh((lam0 - p.m_l)/p.h_l);
ups0 = p.h_e*atanh((eta0 - p.m_e)/p.h_e);
y0 = [z0(:); nu0; om0; ups0];
[t, Y] = ode15s(@(t,y) rhs_dvfs(y, p, gam, sk, freeze_eta), t_grid, y0, opts);

nt = numel(t); nU = N*N;
eu = zeros(nt,1); eU = zeros(nt,1); elam = zeros(nt,1); eom = zeros(nt,1);
eeta = zeros(nt,1); ec = zeros(nt,1); Efull = zeros(nt,1);
g_sum = zeros(nt,1); gt_sum = zeros(nt,1); W2 = zeros(nt,1);
Ustar = repmat(p.u_s.', N, 1); Lstar = p.lam_s*ones(N,1);
diag_idx = (1:N).' + ((1:N).' - 1)*N;
for ti = 1:nt
    y = Y(ti,:).';
    Z = reshape(y(1:nU), N, N);
    nu = y(nU+1:nU+N); om = y(nU+N+1:nU+2*N); ups = y(nU+2*N+1:end);
    U = Z; u = p.m_u + p.h_u*tanh(Z(diag_idx)/p.h_u); U(diag_idx) = u;
    lam = p.m_l + p.h_l*tanh(nu/p.h_l);
    eta = p.m_e + p.h_e*tanh(ups/p.h_e);
    eu(ti) = norm(u - p.u_s);
    eU(ti) = norm(U - repmat(u.', N, 1), 'fro');
    elam(ti) = norm(lam - Lstar);
    eom(ti) = norm(om - p.om_s);
    eeta(ti) = norm(eta - p.eta_s);
    rho = p.P_idle + p.kap.*(u.^3);
    gradPhi = p.w.*(rho - p.P_bar);
    ec(ti) = norm(eta - gradPhi);
    Efull(ti) = norm([U(:) - Ustar(:); lam - Lstar; om - p.om_s; eta - p.eta_s]);
    g_sum(ti) = sum(0.5*p.w.*(rho - p.P_bar).^2 - p.B);
    Phi_star = 0.5*(eta.^2)./p.w + eta.*p.P_bar + p.B;
    gt_sum(ti) = sum(eta.*rho - Phi_star);
    offU = U - Ustar; offU(diag_idx) = 0;
    W2(ti) = breg_div(p.u_s, u, p.m_u, p.h_u) + breg_div(Lstar, lam, p.m_l, p.h_l) ...
           + breg_div(p.eta_s, eta, p.m_e, p.h_e) + 0.5*sum(offU.^2,'all') + 0.5*sum((om - p.om_s).^2);
end
out = struct('t',t,'eu',eu,'eU',eU,'elam',elam,'eom',eom,'eeta',eeta,'ec',ec,'E',Efull, ...
             'g_sum',g_sum,'gt_sum',gt_sum,'W2',W2);
end

function dy = rhs_dvfs(y, p, gam, sk, freeze_eta)
N = p.N; nU = N*N;
Z = reshape(y(1:nU), N, N);
nu = y(nU+1:nU+N); om = y(nU+N+1:nU+2*N); ups = y(nU+2*N+1:end);
diag_idx = (1:N).' + ((1:N).' - 1)*N;
U = Z; u = p.m_u + p.h_u*tanh(Z(diag_idx)/p.h_u); U(diag_idx) = u;
lam = p.m_l + p.h_l*tanh(nu/p.h_l);
eta = p.m_e + p.h_e*tanh(ups/p.h_e);

dZ = -gam*(p.L * U);
sum_diff = sum(p.L .* U, 2);
F = p.q*(u - p.u_ref) + p.c_net*sum_diff;
if sk ~= 0
    F(1) = F(1) + sk*(U(1,4) - p.u_s(4));
    F(4) = F(4) - sk*(U(4,1) - p.u_s(1));
end
rho = p.P_idle + p.kap.*(u.^3);
rho_p = 3*p.kap.*(u.^2);
dZ(diag_idx) = dZ(diag_idx) - (F + eta.*rho_p.*lam);

Phi_star = 0.5*(eta.^2)./p.w + eta.*p.P_bar + p.B;
gtilde = eta.*rho - Phi_star;
dnu = gtilde - p.L*om;
dom = p.L*lam;
if freeze_eta
    dups = zeros(N,1);
else
    grad_Phi_star = eta./p.w + p.P_bar;
    dups = lam .* (rho - grad_Phi_star);
end
dy = [dZ(:); dnu; dom; dups];
end

function [peak, env] = check_13starts_dvfs(p, U0, lam0, om0, eta0, gam, sk, r2, alpha, c_pref, t_grid, opts)
N = p.N; nt = numel(t_grid);
curves = zeros(13, nt);
t_row = t_grid(:).';
s0 = sim_dvfs_cdbpd(p, U0, lam0, om0, eta0, gam, sk, false, t_grid, opts);
curves(1,:) = s0.E(:).' / s0.E(1);
peak = max(curves(1,:) ./ (c_pref*exp(-alpha*t_row)));

[V, D] = eig(p.L); [~, idx] = sort(diag(D)); v_slow = V(:, idx(2)); v_fast = V(:, idx(end));
Ustar = repmat(p.u_s.', N, 1); Lstar = p.lam_s*ones(N,1);
for d_i = 1:12
    dU = zeros(N,N); dL = zeros(N,1); dW = zeros(N,1); dE = zeros(N,1);
    switch d_i
        case 1, dU = repmat(v_slow.', N, 1);
        case 2, dU = repmat(v_fast.', N, 1);
        case 3, dL = v_slow;
        case 4, dL = ones(N,1);
        case 5, dW = v_slow;
        case 6, dW = v_fast;
        case 7, dE = v_slow;
        case 8, dE = ones(N,1);
        case 9, dU = v_slow*v_slow.'; dE = -v_slow;
        case 10, dL = v_slow; dW = -v_slow; dE = v_fast;
        case 11, dU = diag(sin((1:N).')); dW = v_slow; dE = cos((1:N).');
        case 12, dU = sin((1:N).'*1.3 + (1:N)*0.6); dL = -v_slow; dW = v_slow; dE = v_slow;
    end
    dW = dW - mean(dW);
    s_lo = 0; s_hi = 0.05;
    while eval_W2(p, Ustar + s_hi*dU, Lstar + s_hi*dL, p.om_s + s_hi*dW, p.eta_s + s_hi*dE) < 0.99*r2
        s_hi = s_hi*1.5;
    end
    for it = 1:45
        sm = 0.5*(s_lo + s_hi);
        if eval_W2(p, Ustar + sm*dU, Lstar + sm*dL, p.om_s + sm*dW, p.eta_s + sm*dE) > 0.99*r2, s_hi = sm; else, s_lo = sm; end
    end
    sm = s_lo;
    si = sim_dvfs_cdbpd(p, Ustar + sm*dU, Lstar + sm*dL, p.om_s + sm*dW, p.eta_s + sm*dE, gam, sk, false, t_grid, opts);
    curves(d_i+1,:) = si.E(:).' / si.E(1);
    peak = max(peak, max(curves(d_i+1,:) ./ (c_pref*exp(-alpha*t_row))));
end
env = struct('t', t_grid, 'curves', curves, 'max_curve', max(curves, [], 1), 'min_curve', min(curves, [], 1));
end

function W = eval_W2(p, U, lam, om, eta)
N = p.N; u = diag(U);
if any(abs(u - p.m_u) >= 0.999*p.h_u) || any(abs(lam - p.m_l) >= 0.999*p.h_l) || any(abs(eta - p.m_e) >= 0.999*p.h_e)
    W = inf; return;
end
offU = U - repmat(p.u_s.', N, 1); offU(1:N+1:end) = 0;
W = breg_div(p.u_s, u, p.m_u, p.h_u) + breg_div(p.lam_s*ones(N,1), lam, p.m_l, p.h_l) ...
  + breg_div(p.eta_s, eta, p.m_e, p.h_e) + 0.5*sum(offU.^2,'all') + 0.5*sum((om - p.om_s).^2);
end

function roa = run_40start_roa_dvfs(p, gam, sk, r2, t_grid)
N = p.N; nt = numel(t_grid); nS = 40;
opts_roa = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', 0.02);
W20 = zeros(nS,1); g0 = zeros(nS,1); final_err = zeros(nS,1); final_ec = zeros(nS,1); final_g = zeros(nS,1);
E_curves = zeros(nS, nt);
rng(20261226, 'twister');
for k = 1:nS
    u_init = 1.3 + 2.0*rand(N,1);
    lam_init = 0.8 + 3.6*rand(N,1);
    eta_init = (p.m_e - 0.72*p.h_e) + 1.44*p.h_e*rand(N,1);
    U_init = repmat(u_init.', N, 1) + 0.15*(2*rand(N,N) - 1);
    for i = 1:N, U_init(i,i) = u_init(i); end
    om_init = zeros(N,1);
    W20(k) = eval_W2(p, U_init, lam_init, om_init, eta_init);
    rho0 = p.P_idle + p.kap.*(u_init.^3);
    g0(k) = sum(0.5*p.w.*(rho0 - p.P_bar).^2 - p.B);
    simk = sim_dvfs_cdbpd(p, U_init, lam_init, om_init, eta_init, gam, sk, false, t_grid, opts_roa);
    E_curves(k,:) = simk.E.';
    final_err(k) = simk.eu(end);
    final_ec(k) = simk.ec(end);
    final_g(k) = abs(simk.g_sum(end));
end
roa = struct('t',t_grid,'W20',W20,'W20_ratio',W20/r2,'g0',g0,'final_err',final_err, ...
             'final_ec',final_ec,'final_g',final_g,'E_curves',E_curves,'n_conv',sum(final_err < 1e-4));
end

function out = sim_four_cdbpd(p, X0, lam0, om0, eta0, t_grid, opts)
N = 4; z0 = X0;
for i = 1:N, z0(i,i) = p.h_x*atanh((X0(i,i) - p.m_x)/p.h_x); end
nu0 = p.h_l*atanh((lam0 - p.m_l)/p.h_l);
ups0 = p.h_e*atanh((eta0 - p.m_e)/p.h_e);
y0 = [z0(:); nu0; om0; ups0];
[t, Y] = ode15s(@(t,y) rhs_four_cdbpd(y, p), t_grid, y0, opts);

nt = numel(t); x_tr = zeros(nt,4); ec = zeros(nt,1); rkkt = zeros(nt,1); gbr = zeros(nt,1);
dist_s = zeros(nt,1); g_tr = zeros(nt,1);
diag_idx = (1:4).' + ((1:4).' - 1)*4;
for ti = 1:nt
    y = Y(ti,:).';
    Z = reshape(y(1:16), 4, 4); nu = y(17:20); ups = y(25:28);
    x = p.m_x + p.h_x*tanh(Z(diag_idx)/p.h_x);
    lam = p.m_l + p.h_l*tanh(nu/p.h_l);
    eta = p.m_e + p.h_e*tanh(ups/p.h_e);
    x_tr(ti,:) = x.';
    dist_s(ti) = norm(x - p.x_s);
    ec(ti) = norm(eta - p.w.*(x.^2 - p.ac));
    g_tr(ti) = sum(0.5*p.w.*(x.^2 - p.ac).^2 - p.B);
    [rkkt(ti), gbr(ti)] = four_kkt_gbr(p, x, lam);
end
idx_z = find(x_tr(:,3) >= 0, 1);
t_zero = interp1(x_tr(idx_z-1:idx_z,3), t(idx_z-1:idx_z), 0);
out = struct('t',t,'x',x_tr,'dist_s',dist_s,'ec',ec,'rkkt',rkkt,'gbr',gbr,'g',g_tr, ...
             't_zero',t_zero,'peak_g',max(g_tr));
end

function dy = rhs_four_cdbpd(y, p)
Z = reshape(y(1:16), 4, 4); nu = y(17:20); om = y(21:24); ups = y(25:28);
diag_idx = (1:4).' + ((1:4).' - 1)*4;
X = Z; x = p.m_x + p.h_x*tanh(Z(diag_idx)/p.h_x); X(diag_idx) = x;
lam = p.m_l + p.h_l*tanh(nu/p.h_l);
eta = p.m_e + p.h_e*tanh(ups/p.h_e);
dZ = -p.gam*(p.L * X);
F = p.q.*(x - p.xref) + sum(p.L .* X, 2);
dZ(diag_idx) = dZ(diag_idx) - (F + 2*x.*eta.*lam);
rho = x.^2 - p.ac;
gtilde = eta.*rho - (0.5*(eta.^2)./p.w + p.B);
dnu = gtilde - p.L*om;
dom = p.L*lam;
dups = lam.*(rho - eta./p.w);
dy = [dZ(:); dnu; dom; dups];
end

function out = sim_four_direct(p, X0, lam0, om0, t_grid, opts)
N = 4; z0 = X0;
for i = 1:N, z0(i,i) = p.h_x*atanh((X0(i,i) - p.m_x)/p.h_x); end
nu0 = p.h_l*atanh((lam0 - p.m_l)/p.h_l);
y0 = [z0(:); nu0; om0];
[t, Y] = ode15s(@(t,y) rhs_four_direct(y, p), t_grid, y0, opts);

nt = numel(t); x_tr = zeros(nt,4); rkkt = zeros(nt,1); gbr = zeros(nt,1); dist_kkt = zeros(nt,1);
diag_idx = (1:4).' + ((1:4).' - 1)*4;
for ti = 1:nt
    y = Y(ti,:).';
    Z = reshape(y(1:16), 4, 4); nu = y(17:20);
    x = p.m_x + p.h_x*tanh(Z(diag_idx)/p.h_x);
    lam = p.m_l + p.h_l*tanh(nu/p.h_l);
    x_tr(ti,:) = x.';
    dist_kkt(ti) = norm(x - p.x_kkt);
    [rkkt(ti), gbr(ti)] = four_kkt_gbr(p, x, lam);
end
out = struct('t',t,'x',x_tr,'dist_kkt',dist_kkt,'rkkt',rkkt,'gbr',gbr);
end

function dy = rhs_four_direct(y, p)
Z = reshape(y(1:16), 4, 4); nu = y(17:20); om = y(21:24);
diag_idx = (1:4).' + ((1:4).' - 1)*4;
X = Z; x = p.m_x + p.h_x*tanh(Z(diag_idx)/p.h_x); X(diag_idx) = x;
lam = p.m_l + p.h_l*tanh(nu/p.h_l);
dZ = -p.gam*(p.L * X);
F = p.q.*(x - p.xref) + sum(p.L .* X, 2);
gp = 2*p.w.*x.*(x.^2 - p.ac);
dZ(diag_idx) = dZ(diag_idx) - (F + gp.*lam);
gval = 0.5*p.w.*(x.^2 - p.ac).^2 - p.B;
dnu = gval - p.L*om;
dom = p.L*lam;
dy = [dZ(:); dnu; dom];
end

function out = sim_four_scarabaggio(p, x0, tau, K)
% Scarabaggio et al. (2025), Eq. (14).
x = x0;
x_tr = zeros(K+1, 4); dist_kkt = zeros(K+1,1); dist_s = zeros(K+1,1);
rkkt = zeros(K+1,1); gbr = zeros(K+1,1);
x_tr(1,:) = x.'; dist_kkt(1) = norm(x - p.x_kkt); dist_s(1) = norm(x - p.x_s);
lam_est = 9.0*ones(4,1);
[rkkt(1), gbr(1)] = four_kkt_gbr(p, x, lam_est);

for k = 1:K
    Fk = p.q.*(x - p.xref) + p.L*x;
    y = min(2.5, max(-2.5, x - tau*Fk));
    gy = sum(0.5*p.w.*(y.^2 - p.ac).^2 - p.B);
    if gy <= 0
        x = y; lam_est = zeros(4,1);
    else
        z_of_mu = @(mu) arrayfun(@(i) solve_proj_1d(y(i), p.w(i), p.ac(i), mu), (1:4).');
        mu_lo = 0; mu_hi = 0.05;
        while sum(0.5*p.w.*(z_of_mu(mu_hi).^2 - p.ac).^2 - p.B) > 0
            mu_hi = mu_hi*2;
        end
        for it = 1:55
            mm = 0.5*(mu_lo + mu_hi);
            zm = z_of_mu(mm);
            if sum(0.5*p.w.*(zm.^2 - p.ac).^2 - p.B) > 0, mu_lo = mm; else, mu_hi = mm; end
        end
        x = z_of_mu(mu_hi);
        lam_est = (mu_hi / tau)*ones(4,1);
    end
    x_tr(k+1,:) = x.';
    dist_kkt(k+1) = norm(x - p.x_kkt);
    dist_s(k+1) = norm(x - p.x_s);
    [rkkt(k+1), gbr(k+1)] = four_kkt_gbr(p, x, lam_est);
end
out = struct('k',(0:K).','t',(0:K).'*tau,'x',x_tr,'dist_kkt',dist_kkt,'dist_s',dist_s,'rkkt',rkkt,'gbr',gbr);
end

function zi = solve_proj_1d(yi, wi, aci, mu)
% The stationarity equation for a fixed projection multiplier is cubic.
r = roots([2*mu*wi, 0, 1 - 2*mu*wi*aci, -yi]);
rr = real(r(abs(imag(r)) < 1e-10));
rr = min(2.5, max(-2.5, rr));
vals = 0.5*(rr - yi).^2 + mu*0.5*wi*(rr.^2 - aci).^2;
[~, idx] = min(vals);
zi = rr(idx);
end

function [rkkt, gbr] = four_kkt_gbr(p, x, lam)
F = p.q.*(x - p.xref) + p.L*x;
gp = 2*p.w.*x.*(x.^2 - p.ac);
gval = 0.5*p.w.*(x.^2 - p.ac).^2 - p.B;
rkkt = norm(F + lam.*gp) + norm(lam - mean(lam)) + abs(sum(gval));
gbr = 0; any_feas = false;
for i = 1:4
    rem_g = sum(gval) - gval(i);
    rhs = 2*(p.B(i) - rem_g)/p.w(i);
    if rhs < 0, continue; end
    any_feas = true;
    sr = sqrt(rhs);
    % Feasibility bounds the square of the unilateral decision.
    s_lo = max(0, p.ac(i) - sr); s_hi = min(6.25, p.ac(i) + sr);
    nbr_sum = sum(x(p.L(i,:) < 0));
    y_unc = (p.q(i)*p.xref(i) + nbr_sum)/(p.q(i) + 2);
    cands = [min(-sqrt(s_lo), max(-sqrt(s_hi), y_unc)), max(sqrt(s_lo), min(sqrt(s_hi), y_unc))];
    fi_cur = 0.5*p.q(i)*(x(i) - p.xref(i))^2 + 0.5*sum((x(i) - x(p.L(i,:)<0)).^2);
    fi_best = min(arrayfun(@(yc) 0.5*p.q(i)*(yc - p.xref(i))^2 + 0.5*sum((yc - x(p.L(i,:)<0)).^2), cands));
    gbr = max(gbr, max(0, fi_cur - fi_best));
end
if ~any_feas, gbr = NaN; end
end

function rk = sim_four_cdbpd_rk4(p, X0, lam0, om0, eta0, T, h)
z0 = X0;
for i = 1:4, z0(i,i) = p.h_x*atanh((X0(i,i) - p.m_x)/p.h_x); end
nu0 = p.h_l*atanh((lam0 - p.m_l)/p.h_l);
ups0 = p.h_e*atanh((eta0 - p.m_e)/p.h_e);
y = [z0(:); nu0; om0; ups0];
for k = 1:round(T/h)
    k1 = rhs_four_cdbpd(y, p);
    k2 = rhs_four_cdbpd(y + 0.5*h*k1, p);
    k3 = rhs_four_cdbpd(y + 0.5*h*k2, p);
    k4 = rhs_four_cdbpd(y + h*k3, p);
    y = y + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
end
Z = reshape(y(1:16), 4, 4);
diag_idx = (1:4).' + ((1:4).' - 1)*4;
x = p.m_x + p.h_x*tanh(Z(diag_idx)/p.h_x);
rk = struct('dist_s_end', norm(x - p.x_s));
end

function sp = spectral_convex_d2(N, L, q, c_net, lam_s, x_s, a1, k1, c12, a2, k2, c21, hth, hph, gam)
n = 2; d = 2;
[Q0, ~] = qr(ones(N,1)); Qp = Q0(:,2:N);
nx = N*N*n; nl = N*d; nw = (N-1)*d;
M = zeros(nx+nl+nw);
ix = @(i,k,r) ((i-1)*N + (k-1))*n + r;
il = @(i,m) nx + (i-1)*d + m;
for i = 1:N
    for r = 1:n
        row = ix(i,i,r); h = hth(i,r); deg = L(i,i);
        M(row, ix(i,i,r)) = M(row, ix(i,i,r)) - h*(q + c_net*deg);
        for k = 1:N
            if k ~= i && L(i,k) < 0, M(row, ix(i,k,r)) = M(row, ix(i,k,r)) + h*c_net; end
        end
        if r == 1, h_g = 2*lam_s(1)*k1; else, h_g = 2*lam_s(2)*k2; end
        M(row, ix(i,i,r)) = M(row, ix(i,i,r)) - h*h_g;
        Ji = [a1 + 2*k1*x_s(i,1), c12; c21, a2 + 2*k2*x_s(i,2)];
        for m = 1:d, M(row, il(i,m)) = M(row, il(i,m)) - h*Ji(m,r); end
        for j = 1:N, M(row, ix(j,i,r)) = M(row, ix(j,i,r)) - h*gam*L(i,j); end
    end
    for k = 1:N
        if k == i, continue; end
        for r = 1:n
            for j = 1:N, M(ix(i,k,r), ix(j,k,r)) = M(ix(i,k,r), ix(j,k,r)) - gam*L(i,j); end
        end
    end
    Ji = [a1 + 2*k1*x_s(i,1), c12; c21, a2 + 2*k2*x_s(i,2)];
    for m = 1:d
        for r = 1:n, M(il(i,m), ix(i,i,r)) = M(il(i,m), ix(i,i,r)) + hph(i,m)*Ji(m,r); end
    end
end
Ld_red = kron(L*Qp, eye(d));
Hp_diag = diag(reshape(hph.', [], 1));
M(nx+1:nx+nl, nx+nl+1:end) = -Hp_diag * Ld_red;
M(nx+nl+1:end, nx+1:nx+nl) = kron(Qp.'*L, eye(d));
sp = -max(real(eig(M)));
end

function sp = spectral_dvfs(N, L, q, c_net, sk, lam_s, u_s, kap, w, eta_s, m_u, h_u, m_e, h_e, gam)
[Q0, ~] = qr(ones(N,1)); Qp = Q0(:,2:N);
nu = N*N; nl = N; nw = N-1; ne = N;
M = zeros(nu+nl+nw+ne);
iu = @(i,k) (i-1)*N + k; il = @(i) nu + i; ie = @(i) nu + nl + nw + i;
hth = 1 - ((u_s - m_u)/h_u).^2;
hph = ones(N,1);
hpi = 1 - ((eta_s - m_e)/h_e).^2;
rho_p = 3*kap.*u_s.^2; rho_pp = 6*kap.*u_s;
for i = 1:N
    row = iu(i,i); h = hth(i); deg = L(i,i);
    M(row, iu(i,i)) = M(row, iu(i,i)) - h*(q + c_net*deg + lam_s*eta_s(i)*rho_pp(i));
    for k = 1:N
        if k ~= i && L(i,k) < 0, M(row, iu(i,k)) = M(row, iu(i,k)) + h*c_net; end
    end
    if i == 1, M(row, iu(1,4)) = M(row, iu(1,4)) - h*sk; end
    if i == 4, M(row, iu(4,1)) = M(row, iu(4,1)) + h*sk; end
    M(row, il(i)) = M(row, il(i)) - h*eta_s(i)*rho_p(i);
    M(row, ie(i)) = M(row, ie(i)) - h*lam_s*rho_p(i);
    for j = 1:N, M(row, iu(j,i)) = M(row, iu(j,i)) - h*gam*L(i,j); end
    for k = 1:N
        if k == i, continue; end
        for j = 1:N, M(iu(i,k), iu(j,k)) = M(iu(i,k), iu(j,k)) - gam*L(i,j); end
    end
    M(il(i), iu(i,i)) = hph(i)*eta_s(i)*rho_p(i);
    M(ie(i), iu(i,i)) = hpi(i)*lam_s*rho_p(i);
    M(ie(i), ie(i)) = -hpi(i)*lam_s/w(i);
end
M(nu+1:nu+nl, nu+nl+1:nu+nl+nw) = -diag(hph)*(L*Qp);
M(nu+nl+1:nu+nl+nw, nu+1:nu+nl) = Qp.'*L;
sp = -max(real(eig(M)));
end
