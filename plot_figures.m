function plot_figures()
%PLOT_FIGURES Generate Figs. 2-5 from the saved simulation trajectories.

here    = fileparts(mfilename('fullpath'));
res_mat = fullfile(here, 'results', 'simulation_results.mat');
fig_dir = fullfile(here, 'figures');
if ~isfolder(fig_dir), mkdir(fig_dir); end

if ~isfile(res_mat)
    error('Run run_simulations before plotting.');
end
S = load(res_mat);

c_blue   = [ 31, 119, 180]/255;
c_orange = [255, 127,  14]/255;
c_green  = [ 44, 160,  44]/255;
c_red    = [214,  39,  40]/255;
c_purple = [148, 103, 189]/255;
c_teal   = [  0, 158, 175]/255;
c_slate  = [ 47,  72,  88]/255;
c_edge   = [ 76,  92, 104]/255;
c_ink    = [ 25,  25,  25]/255;

make_fig2();
make_fig3();
make_fig4();
make_fig5();

    function f = new_canvas(W, H)
        f = figure('Visible', 'off', 'Color', 'w', ...
            'Units', 'inches', 'Position', [0.5 0.5 W H], ...
            'PaperUnits', 'inches', 'PaperSize', [W H], ...
            'PaperPositionMode', 'manual', 'PaperPosition', [0 0 W H]);
        set(f, 'DefaultTextInterpreter', 'latex', ...
               'DefaultAxesTickLabelInterpreter', 'latex', ...
               'DefaultLegendInterpreter', 'latex');
    end

    function ax = styled_axes(f, pos)
        ax = axes('Parent', f, 'Units', 'normalized', 'Position', pos, ...
            'NextPlot', 'add', 'Color', 'w', 'Box', 'on', ...
            'FontName', 'Times New Roman', 'FontSize', 8.2, ...
            'LineWidth', 0.75, 'XColor', c_ink, 'YColor', c_ink, ...
            'TickLabelInterpreter', 'latex', 'TickDir', 'in', ...
            'TickLength', [0.016 0.016], ...
            'XGrid', 'on', 'YGrid', 'on', ...
            'GridColor', [0.84 0.86 0.88], 'GridAlpha', 1.0, ...
            'GridLineStyle', '-', 'XMinorGrid', 'off', 'YMinorGrid', 'off', ...
            'YMinorTick', 'off', 'Layer', 'bottom');
        ax.Toolbar.Visible = 'off';
    end

    function set_log_y(ax, yl, exp_ticks)
        set(ax, 'YScale', 'log', 'YLim', yl, 'YTick', 10.^exp_ticks, ...
            'YMinorTick', 'off', 'YMinorGrid', 'off', 'YGrid', 'on');
    end

    function panel_title(ax, str)
        title(ax, str, 'Interpreter', 'latex', 'FontSize', 9.0, ...
            'FontWeight', 'normal', 'Color', c_ink);
    end

    function axis_labels(ax, xl, yl)
        if ~isempty(xl), xlabel(ax, xl, 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', c_ink); end
        if ~isempty(yl), ylabel(ax, yl, 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', c_ink); end
    end

    function save_eps(f, stem)
        drawnow;
        file = fullfile(fig_dir, [stem '.eps']);
        print(f, file, '-depsc2', '-vector');
        close(f);

        data = fileread(file);
        data = regexprep(data, '(?m)^%%Title:[^\r\n]*', ['%%Title: ' stem '.eps']);
        data = regexprep(data, '(?m)^%%CreationDate:[^\r\n]*[\r\n]+', '');
        data = strrep(data, sprintf('\r\n'), newline);
        fid = fopen(file, 'wt');
        assert(fid >= 0, 'Cannot open %s for writing.', file);
        guard = onCleanup(@() fclose(fid));
        assert(fprintf(fid, '%s', data) >= numel(data), 'Incomplete EPS file.');
        fprintf('  %s.eps\n', stem);
    end

    function make_fig2()
        f = new_canvas(7.10, 2.34);

        ax1 = axes('Parent', f, 'Units', 'normalized', ...
            'Position', [0.018 0.13 0.240 0.72], 'NextPlot', 'add', 'Color', 'w');
        edges = S.E10;
        ang = pi/2 - 2*pi*(0:9)/10;
        vx = cos(ang); vy = sin(ang);
        for e = 1:size(edges,1)
            ij = edges(e,:);
            plot(ax1, vx(ij), vy(ij), '-', 'Color', c_edge, 'LineWidth', 1.05);
        end
        r_node = 0.165; th = linspace(0, 2*pi, 60);
        for i = 1:10
            patch(ax1, vx(i)+r_node*cos(th), vy(i)+r_node*sin(th), 'w', ...
                'EdgeColor', c_slate, 'LineWidth', 1.35);
            text(ax1, vx(i), vy(i), sprintf('$%d$', i), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'Interpreter', 'latex', 'FontSize', 8.1, 'Color', c_ink);
        end
        axis(ax1, 'equal'); axis(ax1, 'off');
        xlim(ax1, [-1.26 1.26]); ylim(ax1, [-1.26 1.26]);
        panel_title(ax1, '(a) Communication graph $\mathcal{G}$');

        zc = S.sim1_dbpd_hi;
        ax2 = styled_axes(f, [0.328 0.215 0.280 0.585]);
        plot(ax2, zc.t, max(zc.ex/zc.ex(1), 1e-12),     '-',  'Color', c_blue,  'LineWidth', 1.45);
        plot(ax2, zc.t, max(zc.eX/zc.eX(1), 1e-12),     '--', 'Color', c_red,   'LineWidth', 1.35);
        plot(ax2, zc.t, max(zc.elam/zc.elam(1), 1e-12), '-.', 'Color', c_green, 'LineWidth', 1.35);
        xlim(ax2, [0 12]); xticks(ax2, 0:3:12);
        set_log_y(ax2, [2e-10 10^1.7], [-8 -6 -4 -2 0]);
        axis_labels(ax2, 'Time $t$ (s)', 'Normalized channel error');
        panel_title(ax2, '(b) Convex MEC game (DBPD, $d=2$)');

        in2 = styled_axes(f, [0.514 0.640 0.086 0.144]);
        set(in2, 'FontSize', 5.8);
        sel = zc.t <= 0.0155;
        plot(in2, 1000*zc.t(sel), zc.ex(sel)/zc.ex(1), '-', 'Color', c_blue, 'LineWidth', 1.05);
        plot(in2, 1000*zc.t(sel), zc.eX(sel)/zc.eX(1), '--', 'Color', c_red, 'LineWidth', 1.05);
        xlim(in2, [0 15]); xticks(in2, [0 15]);
        set_log_y(in2, [2e-3 14], [-2 0]);
        text(in2, 14.3, 4.2, '0--15 ms', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 5.5, 'Color', c_ink, ...
            'BackgroundColor', 'w', 'Margin', 0.3);

        zn = S.sim2_0;
        ax3 = styled_axes(f, [0.686 0.215 0.282 0.585]);
        q1 = plot(ax3, zn.t, max(zn.eu/zn.eu(1), 1e-12),     '-',  'Color', c_blue,   'LineWidth', 1.45);
        q2 = plot(ax3, zn.t, max(zn.eU/zn.eU(1), 1e-12),     '--', 'Color', c_red,    'LineWidth', 1.35);
        q3 = plot(ax3, zn.t, max(zn.elam/zn.elam(1), 1e-12), '-.', 'Color', c_green,  'LineWidth', 1.35);
        q4 = plot(ax3, zn.t, max(zn.ec/zn.ec(1), 1e-12),     ':',  'Color', c_purple, 'LineWidth', 1.65);
        xlim(ax3, [0 12]); xticks(ax3, 0:3:12);
        set_log_y(ax3, [2e-10 10^1.7], [-8 -6 -4 -2 0]);
        axis_labels(ax3, 'Time $t$ (s)', 'Normalized channel error');
        panel_title(ax3, '(c) DVFS game (C-DBPD, $\varsigma=0$)');

        in3 = styled_axes(f, [0.874 0.640 0.086 0.144]);
        set(in3, 'FontSize', 5.8);
        sel = zn.t <= 0.0052;
        plot(in3, 1000*zn.t(sel), zn.eu(sel)/zn.eu(1), '-', 'Color', c_blue, 'LineWidth', 1.05);
        plot(in3, 1000*zn.t(sel), zn.eU(sel)/zn.eU(1), '--', 'Color', c_red, 'LineWidth', 1.05);
        xlim(in3, [0 5]); xticks(in3, [0 5]);
        set_log_y(in3, [5e-4 18], [-3 0]);
        text(in3, 4.75, 4.8, '0--5 ms', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 5.5, 'Color', c_ink, ...
            'BackgroundColor', 'w', 'Margin', 0.3);

        lg = legend(ax3, [q1 q2 q3 q4], ...
            {'Decisions $\|x-x^\circ\|$', 'Estimates $\|X-\mathbf{1}_N\otimes x\|_F$', ...
             'Multipliers $\|\lambda-\lambda^\circ\|$', 'Consistency $e_{\mathrm{c}}$'}, ...
            'Orientation', 'horizontal', 'Interpreter', 'latex', 'FontSize', 7.3, ...
            'Box', 'off', 'Color', 'none');
        lg.ItemTokenSize = [12 6];
        drawnow;
        lp = lg.Position;
        left_x = min(max(0.635 - lp(3)/2, 0.26), 0.985 - lp(3));
        lg.Position = [left_x, 0.905, lp(3), lp(4)];

        save_eps(f, 'fig2_network_conv');
    end

    function make_fig3()
        f = new_canvas(7.10, 2.34);
        d_hi = S.sim1_dbpd_hi;
        d_lo = S.sim1_dbpd_lo;
        b1   = S.sim1_b1;
        b2   = S.sim1_b2;
        t    = d_hi.t;

        ax1 = styled_axes(f, [0.070 0.210 0.246 0.610]);
        y_hi = max(d_hi.ecom/d_hi.ecom(1), 1e-12);
        y_lo = max(d_lo.ecom/d_lo.ecom(1), 1e-12);
        h1 = plot(ax1, t, y_hi, '-', 'Color', c_blue, 'LineWidth', 1.65);
        t_mk = [2, 5, 8, 11, 14];
        idx_mk = arrayfun(@(tm) find(abs(t - tm) == min(abs(t - tm)), 1), t_mk);
        plot(ax1, t, y_lo, '-.', 'Color', c_teal, 'LineWidth', 1.15);
        h2 = plot(ax1, t(idx_mk), y_lo(idx_mk), '-.o', 'Color', c_teal, ...
            'MarkerFaceColor', 'w', 'MarkerSize', 3.7, 'LineWidth', 1.05);
        h3 = plot(ax1, t, max(b1.ecom/b1.ecom(1), 1e-12), '--', 'Color', c_red,    'LineWidth', 1.40);
        h4 = plot(ax1, t, max(b2.ecom/b2.ecom(1), 1e-12), ':',  'Color', c_orange, 'LineWidth', 1.70);
        xlim(ax1, [0 16]); xticks(ax1, 0:4:16);
        set_log_y(ax1, [8e-11 3.5], [-10 -8 -6 -4 -2 0]);
        axis_labels(ax1, 'Time $t$ (s)', '$e_{\mathrm{com}}(t)/e_{\mathrm{com}}(0)$');
        panel_title(ax1, '(a) Multi-baseline benchmark');
        lg1 = legend(ax1, [h1 h2 h3 h4], ...
            {'DBPD ($\gamma=160$)', 'DBPD ($\gamma=60$)', ...
             'Proj.\ Alg.\ 1', 'Adapt.\ Alg.\ 2'}, ...
            'Interpreter', 'latex', 'FontSize', 6.2, 'Box', 'on');
        lg1.ItemTokenSize = [11 5];
        drawnow;
        lp1 = lg1.Position;
        lg1.Position = [0.075, 0.218, lp1(3), lp1(4)];

        ax2 = styled_axes(f, [0.398 0.210 0.246 0.610]);
        g1d = plot(ax2, t, max(abs(d_hi.g1), 1e-13), '-',  'Color', c_blue,   'LineWidth', 1.40);
        g2d = plot(ax2, t, max(abs(d_hi.g2), 1e-13), '-.', 'Color', c_green,  'LineWidth', 1.30);
        g1b = plot(ax2, t, max(abs(b1.g1), 1e-13),   '--', 'Color', c_red,    'LineWidth', 1.35);
        g2b = plot(ax2, t, max(abs(b1.g2), 1e-13),   ':',  'Color', c_orange, 'LineWidth', 1.60);
        xlim(ax2, [0 16]); xticks(ax2, 0:4:16);
        set_log_y(ax2, [1e-13 40], [-12 -9 -6 -3 0]);
        axis_labels(ax2, 'Time $t$ (s)', '$|g_{\Sigma,m}(x(t))|$ ($m=1,2$)');
        panel_title(ax2, '(b) Vector budget residuals ($d=2$)');
        lg2 = legend(ax2, [g1d g2d g1b g2b], ...
            {'DBPD $m=1$', 'DBPD $m=2$', 'Alg.\ 1 $m=1$', 'Alg.\ 1 $m=2$'}, ...
            'Interpreter', 'latex', 'FontSize', 6.1, 'Box', 'on');
        lg2.ItemTokenSize = [9 5];
        drawnow;
        lp2 = lg2.Position;
        lg2.Position = [0.403, 0.218, lp2(3), lp2(4)];

        ax3 = styled_axes(f, [0.728 0.210 0.250 0.610]);
        s10 = S.scal_data{1}; s30 = S.scal_data{2}; s50 = S.scal_data{3};
        sc1 = plot(ax3, s10.t, max(s10.ecom/s10.ecom(1), 1e-10), '-',  'Color', c_blue,   'LineWidth', 1.50);
        sc2 = plot(ax3, s30.t, max(s30.ecom/s30.ecom(1), 1e-10), '--', 'Color', c_green,  'LineWidth', 1.45);
        sc3 = plot(ax3, s50.t, max(s50.ecom/s50.ecom(1), 1e-10), '-.', 'Color', c_purple, 'LineWidth', 1.50);
        xlim(ax3, [0 12]); xticks(ax3, 0:3:12);
        set_log_y(ax3, [1e-8 2.5], [-8 -6 -4 -2 0]);
        axis_labels(ax3, 'Time $t$ (s)', '$e_{\mathrm{com}}(t)/e_{\mathrm{com}}(0)$');
        panel_title(ax3, '(c) Network scalability ($N\le 50$)');
        lg3 = legend(ax3, [sc1 sc2 sc3], ...
            {'$N=10$ (240 states)', '$N=30$ (1920 states)', '$N=50$ (5200 states)'}, ...
            'Interpreter', 'latex', 'FontSize', 6.2, 'Box', 'on');
        lg3.ItemTokenSize = [10 5];
        drawnow;
        lp3 = lg3.Position;
        lg3.Position = [0.733, 0.218, lp3(3), lp3(4)];

        save_eps(f, 'fig3_convex_bench');
    end

    function make_fig4()
        f = new_canvas(7.10, 2.34);
        on  = S.sim2_0;
        off = S.sim2_frozen;
        env = S.env2_sk;
        roa = S.roa;

        ax1 = styled_axes(f, [0.070 0.210 0.246 0.610]);
        h1 = plot(ax1, on.t,  max(on.ec, 1e-12),           '-',  'Color', c_blue,   'LineWidth', 1.45);
        h2 = plot(ax1, on.t,  max(abs(on.g_sum), 1e-12),   '-.', 'Color', c_green,  'LineWidth', 1.30);
        h3 = plot(ax1, off.t, max(off.ec, 1e-12),          '--', 'Color', c_red,    'LineWidth', 1.40);
        h4 = plot(ax1, off.t, max(abs(off.g_sum), 1e-12),  ':',  'Color', c_orange, 'LineWidth', 1.65);
        xlim(ax1, [0 12]); xticks(ax1, 0:3:12);
        set_log_y(ax1, [3e-11 20.0], [-10 -8 -6 -4 -2 0]);
        axis_labels(ax1, 'Time $t$ (s)', 'Consistency and budget error');
        panel_title(ax1, '(a) Canonical ablation ($\varsigma=0$)');
        lg1 = legend(ax1, [h1 h2 h3 h4], ...
            {'C-DBPD $e_{\mathrm{c}}$', 'C-DBPD $|g_\Sigma|$', ...
             'Fixed-$\eta$ $e_{\mathrm{c}}$', 'Fixed-$\eta$ $|g_\Sigma|$'}, ...
            'NumColumns', 2, 'Interpreter', 'latex', 'FontSize', 5.7, 'Box', 'on');
        lg1.ItemTokenSize = [7 4];
        drawnow;
        lp1 = lg1.Position;
        lg1.Position = [0.312 - lp1(3), 0.812 - lp1(4), lp1(3), lp1(4)];

        ax2 = styled_axes(f, [0.398 0.210 0.246 0.610]);
        t2 = env.t(:);
        up = max(env.max_curve(:), 1e-9);
        lo = max(env.min_curve(:), 1e-9);
        h_band = patch(ax2, [t2; flipud(t2)], [lo; flipud(up)], ...
            [0.83 0.90 0.97], 'EdgeColor', 'none');
        h_max  = plot(ax2, t2, up, '-', 'Color', c_blue, 'LineWidth', 1.45);
        h_ref  = plot(ax2, t2, max(env.curves(1,:).', 1e-9), '-.', 'Color', c_red, 'LineWidth', 1.25);
        h_bnd  = plot(ax2, t2, S.cert2_1.c*exp(-S.cert2_1.alpha*t2), 'k--', 'LineWidth', 1.45);
        xlim(ax2, [0 12]); xticks(ax2, 0:3:12);
        set_log_y(ax2, [1e-8 5.0], [-8 -6 -4 -2 0]);
        axis_labels(ax2, 'Time $t$ (s)', '$E(t)/E(0)$');
        panel_title(ax2, '(b) Certified rate ($\varsigma=40$)');
        lg2 = legend(ax2, [h_band h_max h_ref h_bnd], ...
            {'13-start band', 'Sampled max.', 'Reference', '$c\,e^{-\alpha t}$'}, ...
            'NumColumns', 2, 'Interpreter', 'latex', 'FontSize', 5.6, 'Box', 'on');
        lg2.ItemTokenSize = [7 4];
        drawnow;
        lp2 = lg2.Position;
        lg2.Position = [0.402, 0.216, lp2(3), lp2(4)];

        ax3 = styled_axes(f, [0.728 0.210 0.250 0.610]);
        tr = roa.t(:);
        Ec = max(roa.E_curves, 1e-8);
        r_all = plot(ax3, tr, Ec(1,:), '-', 'Color', [0.68 0.80 0.92], 'LineWidth', 0.70);
        for k = 2:size(Ec, 1)
            plot(ax3, tr, Ec(k,:), '-', 'Color', [0.68 0.80 0.92], 'LineWidth', 0.65);
        end
        r_max = plot(ax3, tr, max(Ec, [], 1), '-',  'Color', c_blue, 'LineWidth', 1.45);
        r_med = plot(ax3, tr, median(Ec, 1),  '--', 'Color', c_red,  'LineWidth', 1.35);
        xlim(ax3, [0 12]); xticks(ax3, 0:3:12);
        set_log_y(ax3, [1e-6 1.5e2], [-6 -4 -2 0 2]);
        axis_labels(ax3, 'Time $t$ (s)', 'Full-state error $E(t)$');
        panel_title(ax3, '(c) 40-start wide-domain RoA');
        text(ax3, 11.6, 22, {'40/40 converged', 'Starts up to $4{\times}10^5 r_2$'}, ...
            'HorizontalAlignment', 'right', 'Interpreter', 'latex', 'FontSize', 6.2, 'Color', c_ink);
        lg3 = legend(ax3, [r_all r_max r_med], {'40 wide starts', 'Worst start', 'Median start'}, ...
            'Interpreter', 'latex', 'FontSize', 6.1, 'Box', 'on');
        lg3.ItemTokenSize = [10 5];
        drawnow;
        lp3 = lg3.Position;
        lg3.Position = [0.733, 0.218, lp3(3), lp3(4)];

        save_eps(f, 'fig4_composite_mech');
    end

    function make_fig5()
        f = new_canvas(7.10, 2.34);
        p4 = S.p4; C = S.sim4_c; D = S.sim4_d; SC = S.sim4_sc;

        ax1 = styled_axes(f, [0.070 0.210 0.244 0.610]);
        xk = p4.x_kkt; xg = p4.x_s;
        patch(ax1, [-0.88 0.88 0.88 -0.88], [-220 -220 85 85], ...
            [0.94 0.94 0.95], 'EdgeColor', 'none');
        cost3 = @(y) 0.5*p4.q(3)*(y - p4.xref(3)).^2 + 0.5*((y - xk(2)).^2 + (y - xk(4)).^2);
        for sgn = [-1 1]
            yy = sort(sgn*linspace(0.88, 1.50, 140));
            plot(ax1, yy, cost3(yy) - cost3(xk(3)), '-', 'Color', c_blue, 'LineWidth', 1.55);
        end
        plot(ax1, [-1.74 1.78], [0 0], 'k:', 'LineWidth', 0.75);
        gap3 = cost3(xk(3)) - cost3(xg(3));
        plot(ax1, xk(3), 0, 's', 'MarkerSize', 5.0, 'LineWidth', 1.15, ...
            'MarkerEdgeColor', c_red, 'MarkerFaceColor', 'w');
        plot(ax1, xg(3), -gap3, 'o', 'MarkerSize', 5.0, 'LineWidth', 1.15, ...
            'MarkerEdgeColor', c_blue, 'MarkerFaceColor', c_blue);
        text(ax1, 0, 38, 'Infeasible', 'HorizontalAlignment', 'center', ...
            'Interpreter', 'latex', 'FontSize', 7.1, 'Color', [0.40 0.40 0.44]);
        text(ax1, -0.94, -32, '$-0.88$', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 7.1, 'Color', c_red);
        text(ax1, 1.72, -108, '$-180.16$', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 6.8, 'Color', c_blue, ...
            'BackgroundColor', 'w', 'Margin', 0.4);
        xlim(ax1, [-1.74 1.78]); xticks(ax1, [-1.5 0 1.5]);
        ylim(ax1, [-220 85]); yticks(ax1, [-180 -120 -60 0 60]);
        axis_labels(ax1, 'Player $3$ action $y_3$', '$\Delta f_3(y_3,x_{\mathrm{KKT},-3})$');
        panel_title(ax1, '(a) Disjoint feasible intervals');

        ax2 = styled_axes(f, [0.394 0.210 0.252 0.610]);
        p_cols = [c_blue; c_red; c_green; c_purple];
        p_mks  = {'o','s','^','d'};
        sel10C = C.t <= 10.01; sel10D = D.t <= 10.01;
        plot(ax2, [0 10], [0 0], 'k:', 'LineWidth', 0.75);
        for i = 1:4
            plot(ax2, C.t(sel10C), C.x(sel10C, i), '-',  'Color', p_cols(i,:), 'LineWidth', 1.40);
            plot(ax2, D.t(sel10D), D.x(sel10D, i), '--', 'Color', p_cols(i,:), 'LineWidth', 1.20);
        end
        stagger = [150 550 1100 1800 2450; ...
                   250 700 1300 2000 2501; ...
                   350 850 1500 2150 2501; ...
                   450 980 1650 2300 2501];
        for i = 1:4
            idx_sc = stagger(i,:);
            plot(ax2, SC.t(idx_sc), SC.x(idx_sc, i), p_mks{i}, 'Color', p_cols(i,:), ...
                'MarkerFaceColor', 'w', 'MarkerSize', 2.7, 'LineWidth', 0.80);
        end
        xlim(ax2, [0 10]); xticks(ax2, 0:2:10);
        ylim(ax2, [-1.28 1.80]); yticks(ax2, [-1.0 -0.5 0 0.5 1.0 1.5]);
        axis_labels(ax2, 'Time $t$ (s)', 'Strategies $x_1,\ldots,x_4$');
        panel_title(ax2, '(b) Global escape vs.\ local trapping');
        text(ax2, 9.75, 1.66, 'C-DBPD $\to x^\circ$', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 6.8, 'Color', c_ink);
        text(ax2, 9.75, -1.14, 'Direct \& local proj.\ $\to x_{\mathrm{KKT}}$', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 6.4, 'Color', c_ink);

        in5 = styled_axes(f, [0.498 0.506 0.136 0.168]);
        set(in5, 'FontSize', 5.9);
        sCe = C.t <= 0.0402; sDe = D.t <= 0.0402;
        plot(in5, [0 40], [0 0], 'k:', 'LineWidth', 0.7);
        plot(in5, 1000*C.t(sCe), C.x(sCe, 3), '-',  'Color', c_green, 'LineWidth', 1.15);
        plot(in5, 1000*D.t(sDe), D.x(sDe, 3), '--', 'Color', c_green, 'LineWidth', 1.10);
        plot(in5, 1000*C.t_zero, 0, 'o', 'Color', c_green, 'MarkerFaceColor', 'w', 'MarkerSize', 3.0, 'LineWidth', 0.85);
        text(in5, 1.8, 0.50, '0--40 ms', 'HorizontalAlignment', 'left', ...
            'Interpreter', 'latex', 'FontSize', 5.6, 'Color', c_ink, ...
            'BackgroundColor', 'w', 'Margin', 0.3);
        text(in5, 13.5, -0.44, sprintf('$x_3$: $%.2f$~ms', 1000*C.t_zero), ...
            'Interpreter', 'latex', 'FontSize', 5.9, 'Color', c_ink);
        xlim(in5, [0 40]); xticks(in5, [0 20 40]);
        ylim(in5, [-1.05 0.68]); yticks(in5, [-1 0 0.5]);

        ax3 = styled_axes(f, [0.726 0.210 0.252 0.610]);
        k1 = plot(ax3, C.t, max(C.rkkt, 1e-14), '-',  'Color', c_blue,   'LineWidth', 1.45);
        k2 = plot(ax3, C.t, max(C.gbr, 1e-10),  '-.', 'Color', c_green,  'LineWidth', 1.45);
        k3 = plot(ax3, D.t, max(D.rkkt, 1e-14), '--', 'Color', c_red,    'LineWidth', 1.35);
        k4 = plot(ax3, D.t, D.gbr,              ':',  'Color', c_orange, 'LineWidth', 1.75);
        plot(ax3, SC.t, max(SC.rkkt, 1e-14), '-', 'Color', c_purple, 'LineWidth', 1.05);
        k5 = plot(ax3, SC.t(end), max(SC.rkkt(end), 1e-14), '-s', 'Color', c_purple, ...
            'MarkerFaceColor', 'w', 'MarkerSize', 3.5, 'LineWidth', 1.0);
        k6 = plot(ax3, SC.t(end), SC.gbr(end), '^', 'Color', c_purple, ...
            'MarkerFaceColor', c_purple, 'MarkerSize', 3.9, 'LineWidth', 0.9);
        xlim(ax3, [-3 82]); xticks(ax3, 0:20:80);
        set_log_y(ax3, [1e-15 6e3], [-14 -10 -6 -2 2]);
        axis_labels(ax3, 'Time $t$ (s)', 'KKT residual and $\mathcal{G}_{\mathrm{BR}}$');
        panel_title(ax3, '(c) Stationarity vs.\ optimality');
        lg3 = legend(ax3, [k1 k2 k3 k4 k5 k6], ...
            {'C-DBPD KKT', 'C-DBPD $\mathcal{G}_{\mathrm{BR}}$', ...
             'Direct KKT', 'Direct $\mathcal{G}_{\mathrm{BR}}$', ...
             'Local proj.\ KKT', 'Local proj.\ $\mathcal{G}_{\mathrm{BR}}$'}, ...
            'NumColumns', 2, 'Interpreter', 'latex', 'FontSize', 5.2, 'Box', 'on');
        lg3.ItemTokenSize = [7 4];
        drawnow;
        lp3 = lg3.Position;
        lg3.Position = [0.973 - lp3(3), 0.217, lp3(3), lp3(4)];

        save_eps(f, 'fig5_global_recovery');
    end
end
