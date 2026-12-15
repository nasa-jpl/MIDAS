%COMPARE_ORIENTAVG_BIN_VS_INTERP  Binned vs interpolated MIDAS orientation average.
%
%   Runs MIDAS_MUELLER_ORIENTAVG (Theta bins) and MIDAS_MUELLER_ORIENTAVG_INTERP
%   (interpolation onto exact scattering cones) on the same MIDAS run, prints
%   the differences and overlays the six independent ratios.
%
%   Reading the result
%     - Interior Theta: the two should agree closely.  A systematic gap there
%       means the receiver grid does not resolve the far field (interpolation
%       error) or the bins are too wide (binning error) -- vary NAz / Interp
%       and dTheta to tell which.
%     - Theta near 0 and 180: the interpolated curve is the one to trust; the
%       binned one is a bin average and is often flagged unreliable there.
%     - INTERP_CHECK = true reruns the interpolation with linear instead of
%       spline and twice the azimuths: if that changes the curves, the
%       receiver grid is too coarse for this particle.

clear;  close all;

% ---------------------------------------------------------------- settings
% SIM_DIR : your MIDAS simulation (output) folder, i.e. the folder that
%           contains S_files\, Q_files\ and IncScattDirs.dat.
%           Absolute path, e.g. 'C:\MIDAS_runs\<Outfld_name>\<sim_folder>'
%           or '/home/user/MIDAS_runs/<Outfld_name>/<sim_folder>'
%           The receiver set must be a full (theta,phi) grid ('un').
SIM_DIR = 'path/to/your/MIDAS/simulation/folder';
METHOD  = 'CBFM-E';
INTERP_CHECK = true;

% ------------------------------------------------------------------ run both
fprintf('--- binned ---\n');
Rb = midas_mueller_orientavg(SIM_DIR, 'Method', METHOD, 'dTheta', 1);
fprintf('--- interpolated ---\n');
Ri = midas_mueller_orientavg_interp(SIM_DIR, 'Method', METHOD, 'Theta', Rb.Theta);
if INTERP_CHECK
    fprintf('--- interpolated, linear, 2x azimuths ---\n');
    Rl = midas_mueller_orientavg_interp(SIM_DIR, 'Method', METHOD, 'Theta', Rb.Theta, ...
                                        'Interp', 'linear', 'NAz', 2*Ri.NAz, 'Verbose', false);
end

% ------------------------------------------------------------------ numbers
ok  = Rb.reliable;
nm  = {'P12_P11','P22_P11','P33_P11','P34_P11','P44_P11'};
fprintf('\n                 max |binned - interp| over reliable bins');
if INTERP_CHECK, fprintf('   max |spline - linear|'); end
fprintf('\n');
fprintf('  p11 (rel.)     %10.3e', max(abs(Rb.p11(ok)./Ri.p11(ok) - 1)));
if INTERP_CHECK, fprintf('               %10.3e', max(abs(Ri.p11./Rl.p11 - 1))); end
fprintf('\n');
for j = 1:numel(nm)
    fprintf('  %-12s   %10.3e', nm{j}, max(abs(Rb.(nm{j})(ok) - Ri.(nm{j})(ok))));
    if INTERP_CHECK, fprintf('               %10.3e', max(abs(Ri.(nm{j}) - Rl.(nm{j})))); end
    fprintf('\n');
end
fprintf('  g : binned %.6f   interp %.6f\n', Rb.g, Ri.g);
fprintf('  max symmetry residual : binned %.2e (reliable)   interp %.2e\n', ...
        max(Rb.asym(ok)), max(Ri.asym));

% exact Theta = 0 / 180 (extra forward/backward receivers) vs interpolation:
% the interpolation error where it is largest
if any(Ri.endExact)
    rr = @(M) [M(1), M([2 6 11 12 16]) / M(1)];     % P11 and the five ratios
    fprintf('\n  interp minus exact at the end points (P11 relative, ratios absolute)\n');
    for e = find(Ri.endExact)
        Me = Ri.M(abs(Ri.Theta - Ri.Theta_ends(e)) < 1e-9, :);
        d  = rr(Ri.M_interp_ends(e,:)) - rr(Me);   d(1) = d(1) / Me(1);
        fprintf(['  Theta = %3g : P11 %+.3e  P12/P11 %+.3e  P22/P11 %+.3e  ' ...
                 'P33/P11 %+.3e  P34/P11 %+.3e  P44/P11 %+.3e\n'], Ri.Theta_ends(e), d);
    end
else
    fprintf('\n  no exact end points (files written before NRX was added)\n');
end

% ------------------------------------------------------------------- plots
T = Rb.Theta;
figure('Name','MIDAS orientation average: binned vs interpolated', ...
       'Position',[80 60 1200 740], 'Color','w');

panels = {'p11','P12_P11','P22_P11','P33_P11','P34_P11','P44_P11'};
labels = {'p_{11}','P_{12}/P_{11}','P_{22}/P_{11}','P_{33}/P_{11}','P_{34}/P_{11}','P_{44}/P_{11}'};
for j = 1:6
    subplot(2,3,j);
    yb = Rb.(panels{j});  yb(~ok) = NaN;
    if j == 1
        semilogy(T, yb, 'o', 'MarkerSize',3);  hold on;
        semilogy(T, Ri.(panels{j}), '-', 'LineWidth',1.4);
        if INTERP_CHECK, semilogy(T, Rl.(panels{j}), ':', 'LineWidth',1.2); end
    else
        plot(T, yb, 'o', 'MarkerSize',3);  hold on;
        plot(T, Ri.(panels{j}), '-', 'LineWidth',1.4);
        if INTERP_CHECK, plot(T, Rl.(panels{j}), ':', 'LineWidth',1.2); end
    end
    grid on;  xlim([0 180]);  xticks(0:30:180);
    xlabel('\Theta (deg, = ADDA \theta_s)');  ylabel(labels{j});
    if j == 1
        lg = {'binned (reliable bins)', 'interp (spline)'};
        if INTERP_CHECK, lg{end+1} = 'interp (linear, 2x az)'; end
        legend(lg, 'Location','best');
    end
end
