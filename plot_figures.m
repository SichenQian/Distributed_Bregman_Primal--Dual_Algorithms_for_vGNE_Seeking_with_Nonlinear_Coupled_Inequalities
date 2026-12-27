function plot_figures()
%PLOT_FIGURES Export the 12 EPS panels for Figs. 2-5 from the saved trajectories.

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
c_ink    = [ 25,  25,  25]/255;

W_sub = 2.36;
H_sub = 1.82;
ax_std = [0.220 0.220 0.748 0.742];

make_fig2_panels();
make_fig3_panels();
make_fig4_panels();
make_fig5_panels();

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
            'FontName', 'Times New Roman', 'FontSize', 7.9, ...
            'LineWidth', 0.75, 'XColor', c_ink, 'YColor', c_ink, ...
            'TickLabelInterpreter', 'latex', 'TickDir', 'in', ...
            'TickLength', [0.018 0.018], ...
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

    function axis_labels(ax, xl, yl)
        if ~isempty(xl), xlabel(ax, xl, 'Interpreter', 'latex', 'FontSize', 8.3, 'Color', c_ink); end
        if ~isempty(yl), ylabel(ax, yl, 'Interpreter', 'latex', 'FontSize', 8.3, 'Color', c_ink); end
    end

    function save_eps(f, stem)
        drawnow;
        file = fullfile(fig_dir, [stem '.eps']);
        print(f, file, '-depsc2', '-vector');
        close(f);

        data = fileread(file);
        data = regexprep(data, '(?m)^%%Title:[^\r\n]*', ['%%Title: ' stem '.eps']);
        data = regexprep(data, '(?m)^%%CreationDate:[^\r\n]*[\r\n]+', '');
        data = regexprep(data, '\r\n?', newline);
        fid = fopen(file, 'w');
        assert(fid >= 0, 'Cannot open %s for writing.', file);
        guard = onCleanup(@() fclose(fid));
        assert(fwrite(fid, data, 'char') == numel(data), 'Incomplete EPS file.');
        fprintf('  %s.eps\n', stem);
    end

    function make_fig2_panels()
        f = new_canvas(1.66, 1.66);
        ax = axes('Parent', f, 'Units', 'normalized', ...
            'Position', [0.02 0.02 0.96 0.96], 'NextPlot', 'add', 'Color', 'none');
        edges = S.E10;
        ang = pi/2 - 2*pi*(0:9)/10;
        vx = cos(ang); vy = sin(ang);
        for e = 1:size(edges,1)
            ij = edges(e,:);
            plot(ax, vx(ij), vy(ij), '-', 'Color', [0.44 0.50 0.56], 'LineWidth', 0.85);
        end
        r_node = 0.142; th = linspace(0, 2*pi, 60);
        for i = 1:10
            patch(ax, vx(i)+r_node*cos(th), vy(i)+r_node*sin(th), 'w', ...
                'EdgeColor', c_slate, 'LineWidth', 1.05);
            text(ax, vx(i), vy(i), sprintf('$%d$', i), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'Interpreter', 'latex', 'FontSize', 8.2, 'Color', c_ink);
        end
        axis(ax, 'equal'); axis(ax, 'off');
        xlim(ax, [-1.18 1.18]); ylim(ax, [-1.18 1.18]);
        save_eps(f, 'fig2a');

        zc = S.sim1_dbpd_hi;
        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        p1 = plot(ax, zc.t, max(zc.ex/zc.ex(1), 1e-12),     '-',  'Color', c_blue,  'LineWidth', 1.45);
        p2 = plot(ax, zc.t, max(zc.eX/zc.eX(1), 1e-12),     '--', 'Color', c_red,   'LineWidth', 1.35);
        p3 = plot(ax, zc.t, max(zc.elam/zc.elam(1), 1e-12), '-.', 'Color', c_green, 'LineWidth', 1.35);
        xlim(ax, [0 12]); xticks(ax, 0:3:12);
        set_log_y(ax, [3e-11 10^1.8], [-10 -8 -6 -4 -2 0]);
        axis_labels(ax, 'Time $t$ (s)', 'Normalized channel error');

        lg = legend(ax, [p1 p2 p3], ...
            {'$\|x-x^\circ\|$', '$\|X-\mathbf{1}_N\otimes x\|_F$', '$\|\lambda-\lambda^\circ\|$'}, ...
            'Interpreter', 'latex', 'FontSize', 5.5, 'Box', 'on');
        lg.ItemTokenSize = [8 4];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.232, 0.232, lp(3), lp(4)];

        in2 = styled_axes(f, [0.655 0.705 0.292 0.230]);
        set(in2, 'FontSize', 5.6);
        sel = zc.t <= 0.0155;
        plot(in2, 1000*zc.t(sel), zc.ex(sel)/zc.ex(1), '-', 'Color', c_blue, 'LineWidth', 1.05);
        plot(in2, 1000*zc.t(sel), zc.eX(sel)/zc.eX(1), '--', 'Color', c_red, 'LineWidth', 1.05);
        xlim(in2, [0 15]); xticks(in2, [0 15]);
        set_log_y(in2, [2e-3 18], [-2 0]);
        text(in2, 14.2, 5.0, '0--15 ms', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 5.4, 'Color', c_ink, ...
            'BackgroundColor', 'w', 'Margin', 0.3);
        save_eps(f, 'fig2b');

        zn = S.sim2_0;
        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        q1 = plot(ax, zn.t, max(zn.eu/zn.eu(1), 1e-12),     '-',  'Color', c_blue,   'LineWidth', 1.45);
        q2 = plot(ax, zn.t, max(zn.eU/zn.eU(1), 1e-12),     '--', 'Color', c_red,    'LineWidth', 1.35);
        q3 = plot(ax, zn.t, max(zn.elam/zn.elam(1), 1e-12), '-.', 'Color', c_green,  'LineWidth', 1.35);
        q4 = plot(ax, zn.t, max(zn.ec/zn.ec(1), 1e-12),     ':',  'Color', c_purple, 'LineWidth', 1.65);
        xlim(ax, [0 12]); xticks(ax, 0:3:12);
        set_log_y(ax, [3e-11 10^2.0], [-10 -8 -6 -4 -2 0]);
        axis_labels(ax, 'Time $t$ (s)', 'Normalized channel error');

        lg = legend(ax, [q1 q2 q3 q4], ...
            {'$\|u-u^\circ\|$', '$\|U-\mathbf{1}_N\otimes u\|_F$', ...
             '$\|\lambda-\lambda^\circ\|$', 'Consistency $e_{\mathrm{c}}$'}, ...
            'Interpreter', 'latex', 'FontSize', 5.3, 'Box', 'on');
        lg.ItemTokenSize = [8 4];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.232, 0.232, lp(3), lp(4)];

        in3 = styled_axes(f, [0.662 0.728 0.286 0.212]);
        set(in3, 'FontSize', 5.5);
        sel = zn.t <= 0.0052;
        plot(in3, 1000*zn.t(sel), zn.eu(sel)/zn.eu(1), '-', 'Color', c_blue, 'LineWidth', 1.05);
        plot(in3, 1000*zn.t(sel), zn.eU(sel)/zn.eU(1), '--', 'Color', c_red, 'LineWidth', 1.05);
        xlim(in3, [0 5]); xticks(in3, [0 5]);
        set_log_y(in3, [5e-4 22], [-2 0]);
        text(in3, 4.75, 5.8, '0--5 ms', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 5.3, 'Color', c_ink, ...
            'BackgroundColor', 'w', 'Margin', 0.3);
        save_eps(f, 'fig2c');
    end

    function make_fig3_panels()
        d_hi = S.sim1_dbpd_hi;
        d_lo = S.sim1_dbpd_lo;
        b1   = S.sim1_b1;
        b2   = S.sim1_b2;
        t    = d_hi.t;

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        y_hi = max(d_hi.ecom/d_hi.ecom(1), 1e-12);
        y_lo = max(d_lo.ecom/d_lo.ecom(1), 1e-12);
        h1 = plot(ax, t, y_hi, '-', 'Color', c_blue, 'LineWidth', 1.65);
        t_mk = [2, 5, 8, 11, 14];
        idx_mk = arrayfun(@(tm) find(abs(t - tm) == min(abs(t - tm)), 1), t_mk);
        plot(ax, t, y_lo, '-.', 'Color', c_teal, 'LineWidth', 1.15);
        h2 = plot(ax, t(idx_mk), y_lo(idx_mk), '-.o', 'Color', c_teal, ...
            'MarkerFaceColor', 'w', 'MarkerSize', 3.5, 'LineWidth', 1.00);
        h3 = plot(ax, t, max(b1.ecom/b1.ecom(1), 1e-12), '--', 'Color', c_red,    'LineWidth', 1.40);
        h4 = plot(ax, t, max(b2.ecom/b2.ecom(1), 1e-12), ':',  'Color', c_orange, 'LineWidth', 1.70);
        xlim(ax, [0 16]); xticks(ax, 0:4:16);
        set_log_y(ax, [1e-11 4.0], [-10 -8 -6 -4 -2 0]);
        axis_labels(ax, 'Time $t$ (s)', '$e_{\mathrm{com}}(t)/e_{\mathrm{com}}(0)$');
        lg = legend(ax, [h1 h2 h3 h4], ...
            {'DBPD ($\gamma=160$)', 'DBPD ($\gamma=60$)', ...
             'Proj.\ Alg.\ 1', 'Adapt.\ Alg.\ 2'}, ...
            'Interpreter', 'latex', 'FontSize', 5.6, 'Box', 'on');
        lg.ItemTokenSize = [9 4];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.232, 0.232, lp(3), lp(4)];
        save_eps(f, 'fig3a');

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        g1d = plot(ax, t, max(abs(d_hi.g1), 1e-13), '-',  'Color', c_blue,   'LineWidth', 1.40);
        g2d = plot(ax, t, max(abs(d_hi.g2), 1e-13), '-.', 'Color', c_green,  'LineWidth', 1.30);
        g1b = plot(ax, t, max(abs(b1.g1), 1e-13),   '--', 'Color', c_red,    'LineWidth', 1.35);
        g2b = plot(ax, t, max(abs(b1.g2), 1e-13),   ':',  'Color', c_orange, 'LineWidth', 1.60);
        xlim(ax, [0 16]); xticks(ax, 0:4:16);
        set_log_y(ax, [2e-14 40], [-12 -9 -6 -3 0]);
        axis_labels(ax, 'Time $t$ (s)', '$|g_{\Sigma,m}(x(t))|$ ($m=1,2$)');
        lg = legend(ax, [g1d g2d g1b g2b], ...
            {'DBPD $m=1$', 'DBPD $m=2$', 'Alg.\ 1 $m=1$', 'Alg.\ 1 $m=2$'}, ...
            'Interpreter', 'latex', 'FontSize', 5.6, 'Box', 'on');
        lg.ItemTokenSize = [8 4];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.232, 0.232, lp(3), lp(4)];
        save_eps(f, 'fig3b');

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        s10 = S.scal_data{1}; s30 = S.scal_data{2}; s50 = S.scal_data{3};
        sc1 = plot(ax, s10.t, max(s10.ecom/s10.ecom(1), 1e-10), '-',  'Color', c_blue,   'LineWidth', 1.50);
        sc2 = plot(ax, s30.t, max(s30.ecom/s30.ecom(1), 1e-10), '--', 'Color', c_green,  'LineWidth', 1.45);
        sc3 = plot(ax, s50.t, max(s50.ecom/s50.ecom(1), 1e-10), '-.', 'Color', c_purple, 'LineWidth', 1.50);
        xlim(ax, [0 12]); xticks(ax, 0:3:12);
        set_log_y(ax, [2e-9 3.0], [-8 -6 -4 -2 0]);
        axis_labels(ax, 'Time $t$ (s)', '$e_{\mathrm{com}}(t)/e_{\mathrm{com}}(0)$');
        lg = legend(ax, [sc1 sc2 sc3], ...
            {'$N=10$ (240 states)', '$N=30$ (1920 states)', '$N=50$ (5200 states)'}, ...
            'Interpreter', 'latex', 'FontSize', 5.6, 'Box', 'on');
        lg.ItemTokenSize = [8 4];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.232, 0.232, lp(3), lp(4)];
        save_eps(f, 'fig3c');
    end

    function make_fig4_panels()
        on  = S.sim2_0;
        off = S.sim2_frozen;
        env = S.env2_sk;
        roa = S.roa;

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        h1 = plot(ax, on.t,  max(on.ec, 1e-12),          '-',  'Color', c_blue,   'LineWidth', 1.45);
        h2 = plot(ax, on.t,  max(abs(on.g_sum), 1e-12),  '-.', 'Color', c_green,  'LineWidth', 1.30);
        h3 = plot(ax, off.t, max(off.ec, 1e-12),         '--', 'Color', c_red,    'LineWidth', 1.40);
        h4 = plot(ax, off.t, max(abs(off.g_sum), 1e-12), ':',  'Color', c_orange, 'LineWidth', 1.65);
        xlim(ax, [0 12]); xticks(ax, 0:3:12);
        set_log_y(ax, [3e-11 25.0], [-10 -8 -6 -4 -2 0]);
        axis_labels(ax, 'Time $t$ (s)', 'Consistency and budget error');
        lg = legend(ax, [h1 h2 h3 h4], ...
            {'C-DBPD $e_{\mathrm{c}}$', 'C-DBPD $|g_\Sigma|$', ...
             'Fixed-$\eta$ $e_{\mathrm{c}}$', 'Fixed-$\eta$ $|g_\Sigma|$'}, ...
            'NumColumns', 2, 'Interpreter', 'latex', 'FontSize', 5.5, 'Box', 'on');
        lg.ItemTokenSize = [7 4];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.955 - lp(3), 0.946 - lp(4), lp(3), lp(4)];
        save_eps(f, 'fig4a');

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        t2 = env.t(:);
        up = max(env.max_curve(:), 1e-9);
        lo = max(env.min_curve(:), 1e-9);
        h_band = patch(ax, [t2; flipud(t2)], [lo; flipud(up)], ...
            [0.83 0.90 0.97], 'EdgeColor', 'none');
        h_max  = plot(ax, t2, up, '-', 'Color', c_blue, 'LineWidth', 1.45);
        h_ref  = plot(ax, t2, max(env.curves(1,:).', 1e-9), '-.', 'Color', c_red, 'LineWidth', 1.25);
        h_bnd  = plot(ax, t2, S.cert2_1.c*exp(-S.cert2_1.alpha*t2), 'k--', 'LineWidth', 1.45);
        xlim(ax, [0 12]); xticks(ax, 0:3:12);
        set_log_y(ax, [1.5e-9 5.0], [-8 -6 -4 -2 0]);
        axis_labels(ax, 'Time $t$ (s)', '$E(t)/E(0)$');
        lg = legend(ax, [h_band h_max h_ref h_bnd], ...
            {'13-start band', 'Sampled max.', 'Reference', '$c\,e^{-\alpha t}$'}, ...
            'NumColumns', 2, 'Interpreter', 'latex', 'FontSize', 5.2, 'Box', 'on');
        lg.ItemTokenSize = [6 4];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.232, 0.232, lp(3), lp(4)];
        save_eps(f, 'fig4b');

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        tr = roa.t(:);
        Ec = max(roa.E_curves, 1e-8);
        r_all = plot(ax, tr, Ec(1,:), '-', 'Color', [0.68 0.80 0.92], 'LineWidth', 0.70);
        for k = 2:size(Ec, 1)
            plot(ax, tr, Ec(k,:), '-', 'Color', [0.68 0.80 0.92], 'LineWidth', 0.65);
        end
        r_max = plot(ax, tr, max(Ec, [], 1), '-',  'Color', c_blue, 'LineWidth', 1.45);
        r_med = plot(ax, tr, median(Ec, 1),  '--', 'Color', c_red,  'LineWidth', 1.35);
        xlim(ax, [0 12]); xticks(ax, 0:3:12);
        set_log_y(ax, [1e-6 1.8e2], [-6 -4 -2 0 2]);
        axis_labels(ax, 'Time $t$ (s)', 'Full-state error $E(t)$');
        text(ax, 11.6, 22, {'40/40 converged', 'Starts up to $4{\times}10^5 r_2$'}, ...
            'HorizontalAlignment', 'right', 'Interpreter', 'latex', 'FontSize', 6.0, 'Color', c_ink);
        lg = legend(ax, [r_all r_max r_med], {'40 wide starts', 'Worst start', 'Median start'}, ...
            'Interpreter', 'latex', 'FontSize', 5.8, 'Box', 'on');
        lg.ItemTokenSize = [9 4];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.232, 0.232, lp(3), lp(4)];
        save_eps(f, 'fig4c');
    end

    function make_fig5_panels()
        p4 = S.p4; C = S.sim4_c; D = S.sim4_d; SC = S.sim4_sc;

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, [0.235 0.220 0.733 0.742]);
        xk = p4.x_kkt; xg = p4.x_s;
        patch(ax, [-0.88 0.88 0.88 -0.88], [-220 -220 85 85], ...
            [0.94 0.94 0.95], 'EdgeColor', 'none');
        cost3 = @(y) 0.5*p4.q(3)*(y - p4.xref(3)).^2 + 0.5*((y - xk(2)).^2 + (y - xk(4)).^2);
        for sgn = [-1 1]
            yy = sort(sgn*linspace(0.88, 1.50, 140));
            plot(ax, yy, cost3(yy) - cost3(xk(3)), '-', 'Color', c_blue, 'LineWidth', 1.55);
        end
        plot(ax, [-1.74 1.78], [0 0], 'k:', 'LineWidth', 0.75);
        gap3 = cost3(xk(3)) - cost3(xg(3));
        plot(ax, xk(3), 0, 's', 'MarkerSize', 4.8, 'LineWidth', 1.15, ...
            'MarkerEdgeColor', c_red, 'MarkerFaceColor', 'w');
        plot(ax, xg(3), -gap3, 'o', 'MarkerSize', 4.8, 'LineWidth', 1.15, ...
            'MarkerEdgeColor', c_blue, 'MarkerFaceColor', c_blue);
        text(ax, 0, 38, 'Infeasible', 'HorizontalAlignment', 'center', ...
            'Interpreter', 'latex', 'FontSize', 7.0, 'Color', [0.40 0.40 0.44]);
        text(ax, -0.94, -32, '$-0.88$', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 7.0, 'Color', c_red);
        text(ax, 1.72, -108, '$-180.16$', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 6.7, 'Color', c_blue, ...
            'BackgroundColor', 'w', 'Margin', 0.4);
        xlim(ax, [-1.74 1.78]); xticks(ax, [-1.5 0 1.5]);
        ylim(ax, [-220 85]); yticks(ax, [-180 -120 -60 0 60]);
        axis_labels(ax, 'Player $3$ action $y_3$', '$\Delta f_3(y_3,x_{\mathrm{KKT},-3})$');
        save_eps(f, 'fig5a');

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        p_cols = [c_blue; c_red; c_green; c_purple];
        p_mks  = {'o','s','^','d'};
        sel10C = C.t <= 10.01; sel10D = D.t <= 10.01;
        plot(ax, [0 10], [0 0], 'k:', 'LineWidth', 0.75);
        hp = gobjects(4,1);
        for i = 1:4
            hp(i) = plot(ax, C.t(sel10C), C.x(sel10C, i), '-',  'Color', p_cols(i,:), 'LineWidth', 1.40);
            plot(ax, D.t(sel10D), D.x(sel10D, i), '--', 'Color', p_cols(i,:), 'LineWidth', 1.20);
        end
        stagger = [150 550 1100 1800 2450; ...
                   250 700 1300 2000 2501; ...
                   350 850 1500 2150 2501; ...
                   450 980 1650 2300 2501];
        for i = 1:4
            idx_sc = stagger(i,:);
            plot(ax, SC.t(idx_sc), SC.x(idx_sc, i), p_mks{i}, 'Color', p_cols(i,:), ...
                'MarkerFaceColor', 'w', 'MarkerSize', 2.6, 'LineWidth', 0.80);
        end
        hm1 = plot(ax, NaN, NaN, '-',  'Color', c_ink, 'LineWidth', 1.35);
        hm2 = plot(ax, NaN, NaN, '--', 'Color', c_ink, 'LineWidth', 1.20);
        hm3 = plot(ax, NaN, NaN, 'o',  'Color', c_ink, 'MarkerFaceColor', 'w', 'MarkerSize', 2.8, 'LineWidth', 0.85);
        xlim(ax, [0 10]); xticks(ax, 0:2:10);
        ylim(ax, [-1.22 1.82]); yticks(ax, [-1.0 -0.5 0 0.5 1.0 1.5]);
        axis_labels(ax, 'Time $t$ (s)', 'Strategies $x_1,\ldots,x_4$');
        text(ax, 9.72, 1.66, '$x^\circ$', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 6.8, 'Color', c_ink);
        text(ax, 9.72, -1.07, '$x_{\mathrm{KKT}}$', 'HorizontalAlignment', 'right', ...
            'Interpreter', 'latex', 'FontSize', 6.8, 'Color', c_ink);

        lg = legend(ax, [hp(1) hp(2) hp(3) hp(4) hm1 hm2 hm3], ...
            {'$x_1$', '$x_2$', '$x_3$', '$x_4$', 'C-DBPD', 'Direct', 'Local'}, ...
            'Orientation', 'horizontal', 'NumColumns', 4, ...
            'Interpreter', 'latex', 'FontSize', 5.0, 'Box', 'on');
        lg.ItemTokenSize = [7 4];
        drawnow;
        lp = lg.Position;
        lg_x = 0.220 + 0.748 - lp(3) - 0.012;
        lg_y = 0.359 + (0.503 - 0.359 - lp(4))/2;
        lg.Position = [lg_x, lg_y, lp(3), lp(4)];

        in5 = styled_axes(f, [0.525 0.602 0.412 0.202]);
        set(in5, 'FontSize', 5.6);
        sCe = C.t <= 0.0402; sDe = D.t <= 0.0402;
        plot(in5, [0 40], [0 0], 'k:', 'LineWidth', 0.7);
        plot(in5, 1000*C.t(sCe), C.x(sCe, 3), '-',  'Color', c_green, 'LineWidth', 1.15);
        plot(in5, 1000*D.t(sDe), D.x(sDe, 3), '--', 'Color', c_green, 'LineWidth', 1.10);
        plot(in5, 1000*C.t_zero, 0, 'o', 'Color', c_green, 'MarkerFaceColor', 'w', 'MarkerSize', 2.9, 'LineWidth', 0.85);
        text(in5, 1.8, 0.48, '0--40 ms', 'HorizontalAlignment', 'left', ...
            'Interpreter', 'latex', 'FontSize', 5.4, 'Color', c_ink, ...
            'BackgroundColor', 'w', 'Margin', 0.25);
        text(in5, 13.5, -0.48, sprintf('$x_3$: $%.2f$~ms', 1000*C.t_zero), ...
            'Interpreter', 'latex', 'FontSize', 5.7, 'Color', c_ink);
        xlim(in5, [0 40]); xticks(in5, [0 20 40]);
        ylim(in5, [-1.05 0.68]); yticks(in5, [-1 0 0.5]);
        save_eps(f, 'fig5b');

        f = new_canvas(W_sub, H_sub);
        ax = styled_axes(f, ax_std);
        k1 = plot(ax, C.t, max(C.rkkt, 1e-14), '-',  'Color', c_blue,   'LineWidth', 1.45);
        k2 = plot(ax, C.t, max(C.gbr, 1e-10),  '-.', 'Color', c_green,  'LineWidth', 1.45);
        k3 = plot(ax, D.t, max(D.rkkt, 1e-14), '--', 'Color', c_red,    'LineWidth', 1.35);
        k4 = plot(ax, D.t, D.gbr,              ':',  'Color', c_orange, 'LineWidth', 1.75);
        plot(ax, SC.t, max(SC.rkkt, 1e-14), '-', 'Color', c_purple, 'LineWidth', 1.05);
        k5 = plot(ax, SC.t(end), max(SC.rkkt(end), 1e-14), '-s', 'Color', c_purple, ...
            'MarkerFaceColor', 'w', 'MarkerSize', 3.4, 'LineWidth', 1.0);
        k6 = plot(ax, SC.t(end), SC.gbr(end), '^', 'Color', c_purple, ...
            'MarkerFaceColor', c_purple, 'MarkerSize', 3.8, 'LineWidth', 0.9);
        xlim(ax, [-4 82]); xticks(ax, 0:20:80);
        set_log_y(ax, [2e-16 8e3], [-14 -10 -6 -2 2]);
        axis_labels(ax, 'Time $t$ (s)', 'KKT residual and $\mathcal{G}_{\mathrm{BR}}$');
        lg = legend(ax, [k1 k2 k3 k4 k5 k6], ...
            {'C-DBPD KKT', 'C-DBPD $\mathcal{G}_{\mathrm{BR}}$', ...
             'Direct KKT', 'Direct $\mathcal{G}_{\mathrm{BR}}$', ...
             'Local proj.\ KKT', 'Local proj.\ $\mathcal{G}_{\mathrm{BR}}$'}, ...
            'NumColumns', 2, 'Interpreter', 'latex', 'FontSize', 4.9, 'Box', 'on');
        lg.ItemTokenSize = [6 3];
        drawnow;
        lp = lg.Position;
        lg.Position = [0.895 - lp(3), 0.230, lp(3), lp(4)];
        save_eps(f, 'fig5c');
    end
end
