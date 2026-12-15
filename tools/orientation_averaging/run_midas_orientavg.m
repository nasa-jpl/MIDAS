%RUN_MIDAS_ORIENTAVG  Driver: MIDAS run -> orientation-averaged Mueller matrix
%                     on ADDA's theta = 0:1:180 axis, with validation and plots.
%
%   Edit SIM_DIR / METHOD / FREQS below and run.  Everything else is automatic.
%
%   Pipeline
%     1. read every S_files\Smtable_*.dat (incident direction from its header)
%     2. read the incident and receiver sets from IncScattDirs.dat and attach
%        a quadrature weight to each incident direction (rule chosen from the
%        file's Dist Type: lb -> Lebedev, sd -> equal, un/gl -> product grid,
%        otherwise spherical Voronoi areas; see INCIDENT_WEIGHTS)
%     3. for each (transmitter, receiver) pair: scattering angle Theta, rotate
%        the amplitude matrix into that pair's own scattering plane, form the
%        4x4 Mueller matrix
%     4. weighted-bin in Theta -> the orientation average on 0:1:180
%
%   Why no MIDAS->ADDA angle mapping appears anywhere: for a fixed target the
%   orientation average equals the average over all (incidence, scattering)
%   pairs at fixed mutual angle, and that angle is frame-invariant.  See
%   the header of midas_mueller_orientavg.m (sections 'WHAT THIS DOES' and
%   'POLARIZATION BASIS') and README.md in this folder.
%
%   USE A UNIFORM ('un') RECEIVER RUN.  A run whose receivers are the same
%   Lebedev rule as the incident set shares its octahedral symmetry, so the
%   pairwise angles collapse onto a degenerate discrete set: bins come out
%   empty or dominated by a few orbits.  The validation below detects this.
%
%   Outputs, written to OUTDIR (default: the simulation folder):
%     MIDAS_orientavg_mueller_<TAG>.txt   ADDA-style columns: theta + 16 elements
%     MIDAS_orientavg_<TAG>.mat           the full result struct
%     figures\MIDAS_orientation_average_<TAG>.png
%   TAG = '' builds it from IncScattDirs.dat, e.g. '974LB_6697UN'.
%
%   Multi-frequency runs: the frequencies of the run are read from
%   qtable_<METHOD>.dat (one row per frequency).  FREQS selects the ones to
%   process (in GHz, [] = all).  For each one only its Sim<n>_ files are
%   read, and the frequency is appended to TAG in every output name,
%   e.g. MIDAS_orientavg_mueller_974LB_6697UN_165.00GHz.txt

clear;  close all;

% ---------------------------------------------------------------- settings
% SIM_DIR : your MIDAS simulation (output) folder, i.e. the folder that
%           contains S_files\, Q_files\, qtable_<METHOD>.dat and IncScattDirs.dat.
%           Absolute path, e.g. 'C:\MIDAS_runs\<Outfld_name>\<sim_folder>'
%           or '/home/user/MIDAS_runs/<Outfld_name>/<sim_folder>'
SIM_DIR = 'path/to/your/MIDAS/simulation/folder';
METHOD  = 'CBFM-E';
FREQS   = [];                       % frequencies to process, in GHz: 165 or [89 165]
                                    % [] -> all the frequencies in qtable_<METHOD>.dat
DTHETA  = 1;                        % degrees
TAG     = '';                       % '' -> built from IncScattDirs.dat
INC_WEIGHTS = 'auto';               % auto | lebedev | equal | product | voronoi
DO_CHECKS = true;                   % resolution sweep + half-sample test
OUTDIR  = SIM_DIR;
if isempty(OUTDIR), OUTDIR = pwd; end

% ----------------------------------------------------- frequency selection
% qtable_<METHOD>.dat lists the frequencies of the run, one row each, in the
% order of MIDAS's Sim<n>_ file prefix.
[f_run_Hz, qt_rows] = local_read_qtable(fullfile(SIM_DIR, ['qtable_' METHOD '.dat']));
Nfreq = numel(f_run_Hz);
if isempty(FREQS)
    isel = 1:Nfreq;
else
    isel = zeros(1, numel(FREQS));
    for k = 1:numel(FREQS)
        [d, isel(k)] = min(abs(f_run_Hz - FREQS(k)*1e9));
        if d > 1e-4*FREQS(k)*1e9
            error('run_midas_orientavg:freq', ...
                  '%g GHz is not a frequency of this run. Available (GHz): %s', ...
                  FREQS(k), mat2str(f_run_Hz.'/1e9));
        end
    end
end
% MIDAS prefixes the files with Sim<n>_ when the run has more than 1 frequency
multi = (Nfreq > 1) || ~isempty(dir(fullfile(SIM_DIR, 'S_files', ...
                                    ['Sim1_Smtable_*_' METHOD '.dat'])));

Dirs = read_incscattdirs(SIM_DIR);
if isempty(TAG)
    TAG = sprintf('%d%s', Dirs.inc.N, upper(Dirs.inc.type));
    if ~isempty(Dirs.sca)
        TAG = sprintf('%s_%d%s', TAG, Dirs.sca.N, upper(Dirs.sca.type));
    end
end

% ===================================================== loop over the selected frequencies
% (loop body not indented, to keep it identical to the single-frequency code)
for ik = 1:numel(isel)
kf = isel(ik);
if multi, pfx = sprintf('Sim%d_', kf); else, pfx = ''; end
S_PATTERN = [pfx 'Smtable_*_'  METHOD '.dat'];
Q_PATTERN = [pfx 'Qidtable_*_' METHOD '.dat'];
fstr = sprintf('%.2fGHz', f_run_Hz(kf)/1e9);
TAGf = [TAG '_' fstr];

fprintf(['\n############ MIDAS orientation-averaged Mueller matrix, %s ' ...
         '(%d of %d)\n  %s\n'], fstr, ik, numel(isel), SIM_DIR);
R = midas_mueller_orientavg(SIM_DIR, 'Method', METHOD, 'dTheta', DTHETA, ...
                            'IncWeights', INC_WEIGHTS, 'Pattern', S_PATTERN);
fprintf('  incident set : %d directions, Dist Type = %s -> %s weights\n', ...
        R.winfo.Ninc, R.winfo.label, R.winfo.method);

% =========================================================================
%                              VALIDATION
% =========================================================================
fprintf('\n=== validation ==================================================\n');

% (1) ---- weighted Qidtable  ->  qtable's own orientation averages.
% The sharpest single test: it checks that the right weight sits on the right
% incident direction.  Mis-ordered weights show up here as percent errors.
% Qidtable angles have only 2 decimals, hence the 0.01 deg matching tolerance.
qf = dir(fullfile(SIM_DIR, 'Q_files', Q_PATTERN));
Q  = [];
if ~isempty(qf)
    Q = readmatrix(fullfile(qf(1).folder, qf(1).name), ...
                   'FileType', 'text', 'NumHeaderLines', 1);   % th ph Qext Qabs Qsca Qbk g
    iqw = match_directions(Q(:,1), Q(:,2), R.winfo.th, R.winfo.ph, 0.01);
    wq  = R.winfo.w_all(iqw);  wq = wq / sum(wq);

    fprintf('\n(1) %s-weighted Qidtable  [compare with qtable_%s.dat]\n', ...
            R.winfo.method, METHOD);
    if ~strcmp(R.winfo.method, R.winfo.fortran_rule)
        fprintf(['    NOTE: MIDAS''s own qtable average uses %s weights for ' ...
                 'Dist Type ''%s'', so the two need not agree.\n'], ...
                R.winfo.fortran_rule, R.winfo.type);
    end
    fprintf('    Q_ext %11.4E   Q_abs %11.4E   Q_sca %11.4E   Q_bk %11.4E\n', ...
            sum(wq.*Q(:,3)), sum(wq.*Q(:,4)), sum(wq.*Q(:,5)), sum(wq.*Q(:,6)));
    fprintf('    <g> %11.4E   <g> weighted by Q_sca %11.4E\n', ...
            sum(wq.*Q(:,7)), sum(wq.*Q(:,7).*Q(:,5))/sum(wq.*Q(:,5)));
    fprintf('    qtable  : %s\n', qt_rows{kf});
end

% (2) ---- integral(S11 dOmega) / Q_sca must be CONSTANT across incidences.
% That constant is the normalisation of MIDAS's S; its constancy is what
% validates the receiver weights and the Mueller construction.
iq = [];
if ~isempty(Q)
    try
        iq = match_directions(R.thi, R.phi, Q(:,1), Q(:,2), 0.01);   % file k -> Q row
    catch err
        fprintf('\n(2),(8) skipped: %s\n', err.message);
    end
end
if ~isempty(iq)
    ratio = R.Csca_raw ./ Q(iq,5);
    fprintf(['\n(2) integral(S11 dOmega) / Q_sca over %d incidences\n' ...
             '    mean %.6E   std/mean %.3E   <- must be ~0\n'], ...
            numel(ratio), mean(ratio), std(ratio)/mean(ratio));
end

% (3) ---- asymmetry parameter from the averaged curve
fprintf('\n(3) g from the averaged Theta curve : %.6f\n', R.g);
fprintf('    (compare with the Q_sca-weighted <g> above, not the plain <g>)\n');

% (8) ---- exact forward/backward rows (extra receivers after NRX)
% Optical theorem: Im(V.E_V + H.E_H) in the forward direction is proportional
% to C_ext, so its ratio to Qidtable's Q_ext must be CONSTANT across
% incidences (the constant is MIDAS's S normalisation).  Then: how far the
% old binned Theta = 0 / 180 values were from the exact ones.
if any(isfinite(R.Sco_f)) && ~isempty(iq)
    rOT = imag(R.Sco_f) ./ Q(iq,3);
    fprintf(['\n(8) optical theorem: Im(forward co-pol) / Q_ext over %d incidences\n' ...
             '    mean %.6E   std/mean %.3E   <- must be ~0\n'], ...
            sum(isfinite(rOT)), mean(rOT,'omitnan'), ...
            std(rOT,'omitnan')/abs(mean(rOT,'omitnan')));
end
if any(R.endExact)
    lab  = {'Theta =   0', 'Theta = 180'};
    iRow = [1 numel(R.Theta)];
    rr   = @(M) [M(1), M([2 6 11 12 16]) / M(1)];   % P11 and the five ratios
    fprintf('    old binned minus exact (P11 relative, ratios absolute):\n');
    for e = find(R.endExact)
        Me = R.M(iRow(e), :);   Mb = R.M_bin_ends(e, :);
        d  = rr(Mb) - rr(Me);   d(1) = d(1) / Me(1);
        fprintf(['    %s : P11 %+.3e  P12/P11 %+.3e  P22/P11 %+.3e  ' ...
                 'P33/P11 %+.3e  P34/P11 %+.3e  P44/P11 %+.3e\n'], lab{e}, d);
    end
else
    fprintf(['\n(8) no exact forward/backward rows in these files ' ...
             '(written before NRX was added): end bins stay binned\n']);
end

% (4) ---- block symmetry.  For a randomly oriented, mirror-symmetric ensemble
% the Mueller matrix must collapse to
%     [a1 b1  0  0;  b1 a2  0  0;  0  0 a3 b2;  0  0 -b2 a4]
ok = R.reliable;
fprintf(['\n(4) block-symmetry residuals over the reliable bins, rel. to S11\n' ...
         '    8 vanishing elements     : %.3E\n' ...
         '    S21 = S12, S43 = -S34    : %.3E\n' ...
         '    (large values mean the scattering-plane rotation or the\n' ...
         '     orientation sampling is wrong -- not a physics result)\n'], ...
        max(R.asym(ok)), max(R.asym2(ok)));

% (5) ---- sampling
fprintf(['\n(5) sampling: %d of %d bins reliable (neff >= 25%% of %d incidences)\n' ...
         '    min neff %.0f, median neff %.0f\n'], ...
        sum(ok), numel(ok), numel(R.wi), min(R.neff), median(R.neff));
if any(~ok)
    fprintf('    unreliable Theta: %s deg\n', mat2str(R.Theta(~ok).'));
    fprintf(['    These are thin annuli around each transmitter direction; with\n' ...
             '    a receiver grid coarser in azimuth than the bin width only the\n' ...
             '    high-symmetry incidences land in them.  Widen the bin, or read\n' ...
             '    the endpoints off a dTheta = 2-5 deg run.\n']);
end

if DO_CHECKS
    % (6) ---- bin-width sensitivity
    fprintf('\n(6) resolution sweep\n');
    fprintf('    dTheta   reliable   g          p11(0)     p11(180)\n');
    for dth = [1 2 3 5]
        if dth == DTHETA, Rx = R; else
            Rx = midas_mueller_orientavg(SIM_DIR,'Method',METHOD, ...
                                         'dTheta',dth,'Verbose',false, ...
                                         'IncWeights',INC_WEIGHTS,'Pattern',S_PATTERN);
        end
        fprintf('    %5g    %3d/%-3d   %.6f   %9.3f  %9.4f\n', dth, ...
                sum(Rx.reliable), numel(Rx.reliable), Rx.g, Rx.p11(1), Rx.p11(end));
    end
    fprintf(['    A p11(0) that moves with bin width is resolution-limited in the\n' ...
             '    forward lobe: a disagreement with ADDA there is sampling.\n']);

    % (7) ---- half-sample convergence.  Tests the orientation sample itself,
    % with no reference to ADDA.
    nf = numel(R.wi);
    Ra = midas_mueller_orientavg(SIM_DIR,'Method',METHOD,'dTheta',DTHETA, ...
                                 'Subset',1:2:nf,'Verbose',false,'IncWeights',INC_WEIGHTS, ...
                                 'Pattern',S_PATTERN);
    Rb = midas_mueller_orientavg(SIM_DIR,'Method',METHOD,'dTheta',DTHETA, ...
                                 'Subset',2:2:nf,'Verbose',false,'IncWeights',INC_WEIGHTS, ...
                                 'Pattern',S_PATTERN);
    h  = Ra.reliable & Rb.reliable;
    fprintf(['\n(7) half-sample convergence (odd vs even incidences)\n' ...
             '    max |p11 difference| over reliable bins : %.3f %%\n' ...
             '    g : %.6f  vs  %.6f\n'], ...
            100*max(abs(Ra.p11(h)./Rb.p11(h) - 1)), Ra.g, Rb.g);
end

% =========================================================================
%                                OUTPUT
% =========================================================================
txt = fullfile(OUTDIR, sprintf('MIDAS_orientavg_mueller_%s.txt', TAGf));
fid = fopen(txt, 'w');
fprintf(fid, '# MIDAS orientation-averaged Mueller matrix, ADDA scattering-angle convention\n');
fprintf(fid, '# source   : %s\n', SIM_DIR);
fprintf(fid, '# frequency: %s  (qtable row %d of %d)\n', fstr, kf, Nfreq);
fprintf(fid, ['# %d incident directions (Dist Type = %s, %s weights) x %d receivers ' ...
              '(%s), dTheta = %g deg\n'], ...
        numel(R.wi), R.winfo.label, R.winfo.method, R.nRx, R.rxkind, R.dTheta);
fprintf(fid, '#\n');
fprintf(fid, '# Mueller (phase) matrix, Bohren & Huffman eq. 3.16 convention -- the same\n');
fprintf(fid, '# one ADDA uses.  Columns s11..s44 below are the 16 elements in ROW order:\n');
fprintf(fid, '#\n');
fprintf(fid, '#        P11 P12 P13 P14          cols  2  3  4  5\n');
fprintf(fid, '#        P21 P22 P23 P24                6  7  8  9\n');
fprintf(fid, '#        P31 P32 P33 P34               10 11 12 13\n');
fprintf(fid, '#        P41 P42 P43 P44               14 15 16 17\n');
fprintf(fid, '#\n');
fprintf(fid, '# For a randomly oriented, mirror-symmetric ensemble this must reduce to\n');
fprintf(fid, '#        P11 P12  0   0\n');
fprintf(fid, '#        P12 P22  0   0\n');
fprintf(fid, '#         0   0  P33 P34\n');
fprintf(fid, '#         0   0 -P34 P44\n');
fprintf(fid, '# so the 8 zero entries, and P21-P12 and P43+P34, are a correctness check.\n');
fprintf(fid, '# They are printed as computed, NOT symmetrised.\n');
fprintf(fid, '#\n');
fprintf(fid, '# The named ratio columns at the end are the usual plotting quantities:\n');
fprintf(fid, '#   P12/P11 = -(degree of linear polarization)   P43/P11 = -P34/P11\n');
fprintf(fid, '#   p11     = P11 normalised so its average over 4*pi is 1\n');
fprintf(fid, '# reliable = 1 means the bin is a genuine orientation average (see neff)\n');
fprintf(fid, '#\n');
fprintf(fid, ['theta s11 s12 s13 s14 s21 s22 s23 s24 s31 s32 s33 s34 s41 s42 s43 s44 ' ...
              'P12/P11 P22/P11 P33/P11 P34/P11 P43/P11 P44/P11 p11 neff reliable\n']);
fprintf(fid, ['%7.2f' repmat(' %15.8E',1,16) repmat(' %12.6f',1,6) ' %15.8E %8.1f %2d\n'], ...
        [R.Theta, R.M, ...
         R.P12_P11, R.P22_P11, R.P33_P11, R.P34_P11, R.P43_P11, R.P44_P11, ...
         R.p11, R.neff, double(R.reliable)].');
fclose(fid);
fprintf('\nwrote %s\n', txt);

mat = fullfile(OUTDIR, sprintf('MIDAS_orientavg_%s.mat', TAGf));
f_Hz = f_run_Hz(kf);
save(mat, 'R', 'SIM_DIR', 'METHOD', 'DTHETA', 'f_Hz');
fprintf('wrote %s\n', mat);

% =========================================================================
%                                 PLOTS
% =========================================================================
T = R.Theta;  bad = ~R.reliable;
mk = @(y) local_mask(y, bad);          % blank the unreliable bins

figure('Name', ['MIDAS orientation average - ' TAGf], ...
       'Position', [80 60 1150 740], 'Color', 'w');

subplot(2,3,1);
semilogy(T, mk(R.p11), 'LineWidth', 1.3);  hold on;
semilogy(T(bad), R.p11(bad), 'rx', 'MarkerSize', 7);
grid on;  xlim([0 180]);  xticks(0:30:180);
xlabel('\theta_s  (deg, ADDA convention)');  ylabel('p_{11}');
title('phase function   (<p_{11}> = 1)');
legend('reliable bins', 'under-sampled', 'Location', 'best');

subplot(2,3,2);
plot(T, mk(R.P12_P11), 'LineWidth', 1.3);  grid on;
xlim([0 180]);  xticks(0:30:180);
xlabel('\theta_s  (deg)');  ylabel('P_{12}/P_{11}');
title('P_{12}/P_{11}   (its negative is the DLP)');

subplot(2,3,3);
plot(T, mk(R.P22_P11), 'LineWidth', 1.3);  grid on;
xlim([0 180]);  xticks(0:30:180);  ylim([0 1.05]);
xlabel('\theta_s  (deg)');  ylabel('P_{22}/P_{11}');
title('P_{22}/P_{11}   (= 1 for a sphere)');

subplot(2,3,4);
plot(T, mk(R.P33_P11), 'LineWidth', 1.3);  hold on;
plot(T, mk(R.P44_P11), 'LineWidth', 1.3);  grid on;
xlim([0 180]);  xticks(0:30:180);
xlabel('\theta_s  (deg)');  ylabel('ratio');
legend('P_{33}/P_{11}', 'P_{44}/P_{11}', 'Location', 'best');
title('P_{33}, P_{44}');

subplot(2,3,5);
plot(T, mk(R.P43_P11), 'LineWidth', 1.3);  hold on;
plot(T, mk(-R.P34_P11), '--', 'LineWidth', 1.1);  grid on;
xlim([0 180]);  xticks(0:30:180);
xlabel('\theta_s  (deg)');  ylabel('P_{43}/P_{11}');
legend('P_{43}/P_{11}', '-P_{34}/P_{11}', 'Location', 'best');
title('P_{43}/P_{11}   (the two curves must coincide)');

subplot(2,3,6);
yyaxis left;   plot(T, R.neff, 'LineWidth', 1.2);   ylabel('n_{eff} incidences');
hold on;  yline(0.25*numel(R.wi), ':');
yyaxis right;  semilogy(T, R.asym, 'LineWidth', 1.2);  ylabel('symmetry residual');
grid on;  xlim([0 180]);  xticks(0:30:180);
xlabel('\theta_s  (deg)');
title('sampling  &  symmetry check');

try
    suptitle(sprintf('MIDAS orientation average  -  %s  (%d incidences, %d receivers)', ...
                     strrep(TAGf,'_','\_'), numel(R.wi), R.nRx));
catch
end
figdir = fullfile(OUTDIR, 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
saveas(gcf, fullfile(figdir, sprintf('MIDAS_orientation_average_%s.png', TAGf)), 'png');

end   % ------------------------------------- loop over the selected frequencies
% -------------------------------------------------------------------------
function y = local_mask(y, bad)
    y(bad) = NaN;
end

function [fHz, rows] = local_read_qtable(fname)
% Frequencies (Hz) and raw data rows of a MIDAS qtable_<METHOD>.dat file.
    if ~exist(fname, 'file')
        error('run_midas_orientavg:qtable', ...
              '%s not found: it gives the frequencies of the run.', fname);
    end
    L  = strtrim(splitlines(fileread(fname)));
    i0 = find(startsWith(L, 'freq'), 1);
    if isempty(i0)
        error('run_midas_orientavg:qtable', 'No ''freq'' header line in %s.', fname);
    end
    rows = L(i0+1:end);
    rows = rows(~cellfun(@isempty, rows));
    fHz  = cellfun(@(s) sscanf(s, '%f', 1), rows);
end
