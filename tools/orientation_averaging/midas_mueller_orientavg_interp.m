function R = midas_mueller_orientavg_interp(sim_dir, varargin)
%MIDAS_MUELLER_ORIENTAVG_INTERP  Orientation-averaged Mueller matrix from a MIDAS
%                                run, by INTERPOLATION onto exact scattering cones
%                                instead of binning in Theta.
%
%   R = midas_mueller_orientavg_interp(sim_dir)
%   R = midas_mueller_orientavg_interp(sim_dir, 'Name', value, ...)
%
%   sim_dir : MIDAS simulation folder containing S_files\Smtable_*.dat.  The
%             receiver set must be a full (theta,phi) product grid ('un' or
%             'gl'), the same for every file, with BETA = 0.
%
%   Options
%     'Theta'    scattering angles to evaluate, degrees      (default 0:1:180)
%     'NAz'      azimuth samples on each cone                (default max(72, 2*nphi))
%     'Interp'   griddedInterpolant method: 'spline' |
%                'cubic' | 'linear' | 'makima'               (default 'spline')
%     'Method'   method tag in the file names                (default 'CBFM-E')
%     'Pattern'  full file glob, overrides 'Method'          (default '')
%     'Verbose'  progress printing                           (default true)
%     'MaxFiles' stop after N files (quick smoke test)       (default Inf)
%     'Subset'   indices into the sorted file list           (default all)
%     'IncDirs'  IncScattDirs.dat to use                     (default
%                sim_dir\IncScattDirs.dat)
%     'IncWeights' 'auto' | 'lebedev' | 'equal' | 'product' |
%                'voronoi', or a numeric vector of weights for
%                the full incident list in file order
%                (see INCIDENT_WEIGHTS)                      (default 'auto')
%     'ExactEnds' at Theta = 0 and 180 (if requested), use each incidence's
%                exact forward/backward row (extra receivers after the
%                NRX grid rows, see FWBK_EXACT) instead of
%                interpolating                               (default true)
%
%   Receiver rows: only rows 1:NRX (the product grid) are interpolated.  Rows
%   after NRX are the extra forward/backward receivers of all incidences and
%   are used only for the exact end points.  Files without NRX in the header
%   are treated as grid-only, as before.
%
%   ------------------------------------------------------------------------
%   METHOD
%
%   Same physics as MIDAS_MUELLER_ORIENTAVG (average over all incidences and
%   all azimuths around each incidence at fixed Theta = orientation average),
%   but instead of collecting the receivers that fall inside a Theta bin, the
%   far field of each incidence is INTERPOLATED onto exact points of the cone
%
%       n_s(Theta, alpha) = cos(Theta) n_i + sin(Theta) (cos(alpha) V_i + sin(alpha) H_i)
%
%   for every requested Theta and NAz equally spaced alpha, and the Mueller
%   matrix is averaged over alpha (equal weights) and over incidences (the
%   quadrature weights of the incident set in IncScattDirs.dat, see
%   INCIDENT_WEIGHTS).
%
%   What is interpolated is the Cartesian far-field VECTOR per incident
%   polarization,
%
%       E_V = Svv theta-hat_s + Svh phi-hat_s      (V incident)
%       E_H = Shv theta-hat_s + Shh phi-hat_s      (H incident)
%
%   (MIDAS names are incident-then-received: Svh = V in, H out.)  These are
%   smooth over the whole sphere, including the MIDAS poles (theta_s = 0/180,
%   the x-axis) where theta-hat and phi-hat themselves are undefined.  The
%   interpolation is done in (theta_s, phi_s) with periodic padding in phi.
%
%   Polarization basis: Bohren & Huffman at every point, built directly from
%   the cone parametrization with x' = V_i, y' = H_i, z' = n_i:
%       e_par_i  = cos(a) x' + sin(a) y'      e_perp_i = sin(a) x' - cos(a) y'
%       e_par_s  = theta-hat' of n_s          e_perp_s = -phi-hat' = e_perp_i
%   This is continuous at Theta = 0 and 180, so those points need no special
%   treatment (and at alpha = 0 it coincides with ADDA's frame, x' = incPolX).
%   Then
%       [S2 S3; S4 S1] = [e_par_s; e_perp_s] * [E(e_par_i), E(e_perp_i)]
%   with E(e_par_i)  = cos(a) E_V + sin(a) E_H,
%        E(e_perp_i) = sin(a) E_V - cos(a) E_H.
%
%   Gains over binning: point values at each Theta (as ADDA reports them),
%   no sparse bins at Theta = 0/180, no neff problem.  The limit is the
%   receiver grid itself: it must resolve the far-field pattern (roughly
%   L+1 nodes in theta and 2L+1 in phi, L ~ kR + 4(kR)^(1/3) + 2).
%   Compare against MIDAS_MUELLER_ORIENTAVG and vary NAz / Interp to check.
%
%   ------------------------------------------------------------------------
%   OUTPUT  R  (same field names as MIDAS_MUELLER_ORIENTAVG where they apply)
%
%     .Theta       nT x 1
%     .M           nT x 16  row-major Mueller elements, raw MIDAS units
%     .M4          nT x 4 x 4
%     .P11 .P12_P11 .P22_P11 .P33_P11 .P34_P11 .P43_P11 .P44_P11
%     .a1..a4, b1, b2
%     .p11         phase function normalised to <p11> = 1 over 4*pi
%     .g           asymmetry parameter
%     .asym .asym2 block-symmetry residuals (see MIDAS_MUELLER_ORIENTAVG)
%     .Csca_raw    per-incidence integral of S11 over the receiver grid
%     .thi .phi .wi  incident directions and weights
%     .winfo       how .wi was obtained (see INCIDENT_WEIGHTS)
%     .NAz .Interp .nRx .files
%
%   See also MIDAS_MUELLER_ORIENTAVG, READ_SMTABLE, MUELLER_FROM_AMPL.

    p = inputParser;
    p.addParameter('Theta',   (0:1:180).', @isnumeric);
    p.addParameter('NAz',     [],          @(x) isempty(x) || (isscalar(x) && x >= 4));
    p.addParameter('Interp',  'spline',    @ischar);
    p.addParameter('Method',  'CBFM-E',    @ischar);
    p.addParameter('Pattern', '',          @ischar);
    p.addParameter('Verbose', true,        @(x) islogical(x) || isnumeric(x));
    p.addParameter('MaxFiles', Inf,        @isscalar);
    p.addParameter('Subset',  [],          @isnumeric);
    p.addParameter('IncDirs', '',          @ischar);
    p.addParameter('IncWeights', 'auto',   @(x) ischar(x) || isnumeric(x));
    p.addParameter('ExactEnds', true,      @(x) islogical(x) || isnumeric(x));
    p.parse(varargin{:});
    o = p.Results;
    Theta = o.Theta(:);
    nT    = numel(Theta);

    % ------------------------------- incident & scattering sets of the run
    if isempty(o.IncDirs), o.IncDirs = fullfile(sim_dir, 'IncScattDirs.dat'); end
    Dirs = read_incscattdirs(o.IncDirs);

    % ---------------------------------------------------------------- files
    if isempty(o.Pattern)
        o.Pattern = ['Smtable_*_' o.Method '.dat'];
    end
    L = dir(fullfile(sim_dir, 'S_files', o.Pattern));
    if isempty(L)
        error('midas_mueller_orientavg_interp:nofiles', ...
              'No files matching %s under %s', o.Pattern, fullfile(sim_dir,'S_files'));
    end
    [~, ord] = sort({L.name});  L = L(ord);
    if ~isempty(o.Subset),    L = L(o.Subset);  end
    if isfinite(o.MaxFiles),  L = L(1:min(numel(L), o.MaxFiles));  end
    nf = numel(L);

    % ------------------------------------------------- receiver grid, once
    [~, ~, ~, th_all, ph_all, ~, N] = read_smtable(fullfile(L(1).folder, L(1).name));
    th_s = th_all(1:N);  ph_s = ph_all(1:N);            % N = NRX grid rows
    G   = local_grid(th_s, ph_s);
    w_s = receiver_weights(th_s, ph_s, 'auto', Dirs.sca);   % only for Csca_raw

    tS = [-sind(th_s), cosd(th_s).*cosd(ph_s), cosd(th_s).*sind(ph_s)];   % theta-hat_s
    pS = [zeros(N,1),  -sind(ph_s),            cosd(ph_s)];               % phi-hat_s

    if isempty(o.NAz), o.NAz = max(72, 2*G.np); end
    nA    = o.NAz;
    alpha = (0:nA-1).' * (2*pi/nA);

    % cone geometry in the local incident frame, Theta fastest
    [TT, AA] = ndgrid(Theta, alpha);
    ct = cosd(TT(:));  st = sind(TT(:));
    ca = cos(AA(:));   sa = sin(AA(:));

    F = griddedInterpolant({G.thu, G.phx}, zeros(G.nt, numel(G.phx)), o.Interp, 'nearest');

    % ------------------------------------------------------------- weights
    thi = zeros(nf,1);  phi_ = zeros(nf,1);
    for k = 1:nf
        fid = fopen(fullfile(L(k).folder, L(k).name), 'r');
        hdr = fgetl(fid);  fclose(fid);
        v   = str2double(regexp(hdr, '[-+]?\d*\.?\d+(?:[eEdD][-+]?\d+)?', 'match'));
        thi(k) = v(1);  phi_(k) = v(2);
    end
    [w_i, winfo] = incident_weights(Dirs, thi, phi_, 'IncWeights', o.IncWeights);
    if ~winfo.complete && isempty(o.Subset) && ~isfinite(o.MaxFiles)
        warning('midas_mueller_orientavg_interp:incomplete', ...
                ['%d Smtable files for the %d incident directions listed in %s: ' ...
                 'the missing directions are simply left out of the average.'], ...
                nf, winfo.Ninc, o.IncDirs);
    end

    % ---------------------------------------------------------- accumulate
    sumM  = zeros(nT,16);
    Csca  = zeros(nf,1);
    I     = zeros(nT*nA, 12);
    Mf_k  = nan(nf,16);           % exact forward  Mueller, per incidence
    Mb_k  = nan(nf,16);           % exact backward Mueller, per incidence
    Sco_f = nan(nf,1);            % forward co-pol sum (optical theorem)
    t0    = tic;

    for k = 1:nf
        fk = fullfile(L(k).folder, L(k).name);
        [ti, pi_, beta, tsk, psk, S, nrxk] = read_smtable(fk);

        if nrxk ~= N || numel(tsk) ~= numel(th_all) || ...
           max(abs(tsk - th_all)) > 1e-9 || max(abs(psk - ph_all)) > 1e-9
            error('midas_mueller_orientavg_interp:grid', ...
                  'Receiver rows of %s differ from the first file.', L(k).name);
        end
        if abs(beta) > 1e-9
            error('midas_mueller_orientavg_interp:beta', ...
                  '%s has BETA = %g; only BETA = 0 files are supported.', L(k).name, beta);
        end

        if o.ExactEnds                                  % all rows
            Fe = fwbk_exact(ti, pi_, tsk, psk, S, nA);
            Mf_k(k,:) = Fe.Mf;   Mb_k(k,:) = Fe.Mb;   Sco_f(k) = Fe.Sco_f;
        end
        S = S(1:N,:);                                   % grid rows only

        % Cartesian far-field vectors per incident polarization, on the grid
        EV = S(:,1).*tS + S(:,2).*pS;                   % V in: Svv, Svh
        EH = S(:,3).*tS + S(:,4).*pS;                   % H in: Shv, Shh
        Fr = [real(EV) imag(EV) real(EH) imag(EH)];     % N x 12

        Csca(k) = sum(w_s .* 0.5 .* sum(abs(S).^2, 2)); % S11 is basis-invariant

        % cone points for this incidence
        ni = [cosd(ti),  sind(ti)*cosd(pi_), sind(ti)*sind(pi_)];
        xi = [-sind(ti), cosd(ti)*cosd(pi_), cosd(ti)*sind(pi_)];   % V_i
        yi = [0,         -sind(pi_),         cosd(pi_)];            % H_i

        u     = ca.*xi + sa.*yi;                        % Q x 3, in-plane unit
        ns    = ct.*ni + st.*u;                         % scattered directions

        tq = acosd(max(-1, min(1, ns(:,1))));
        pq = mod(atan2d(ns(:,3), ns(:,2)), 360);

        for c = 1:12
            V2 = reshape(accumarray(G.lin, Fr(:,c), [G.nt*G.np 1]) ./ G.cnt, G.nt, G.np);
            F.Values = V2(:, G.pad);
            I(:,c)   = F(tq, pq);
        end
        EVq = complex(I(:,1:3), I(:,4:6));
        EHq = complex(I(:,7:9), I(:,10:12));

        Mk   = mueller_on_cone(EVq, EHq, ni, xi, yi, ct, st, ca, sa);   % Q x 16
        Mk   = reshape(mean(reshape(Mk, nT, nA, 16), 2), nT, 16);
        sumM = sumM + w_i(k) * Mk;

        if o.Verbose && (mod(k, 50) == 0 || k == nf)
            fprintf('  %4d/%d files  (%.1f s)\n', k, nf, toc(t0));
        end
    end

    % ------------------------------------------------------------- results
    M = sumM;                                           % sum(w_i) = 1

    % exact end points (only if EVERY incidence has its forward/backward row)
    iEnd = [find(abs(Theta) < 1e-9, 1), find(abs(Theta - 180) < 1e-9, 1)];
    tEnd = Theta(iEnd);
    R.M_interp_ends = M(iEnd, :);                       % interpolated, for comparison
    R.Theta_ends    = tEnd;
    R.endExact      = false(size(iEnd));
    if o.ExactEnds
        for e = 1:numel(iEnd)
            Me   = Mf_k;  nm = 'forward';
            if tEnd(e) > 90, Me = Mb_k;  nm = 'backward';  end
            miss = sum(~isfinite(Me(:,1)));
            if miss > 0
                warning('midas_mueller_orientavg_interp:noexact', ...
                        ['%d of %d incidences have no %s row (older files?): ' ...
                         'Theta = %g stays interpolated.'], miss, nf, nm, tEnd(e));
            else
                M(iEnd(e), :)  = w_i.' * Me;
                R.endExact(e)  = true;
            end
        end
    end
    R.Mf_k = Mf_k;   R.Mb_k = Mb_k;   R.Sco_f = Sco_f;

    R.Theta  = Theta;
    R.M      = M;
    R.M4     = permute(reshape(M.', 4, 4, nT), [3 2 1]);
    R.NAz    = nA;
    R.Interp = o.Interp;
    R.nRx    = N;
    R.files  = {L.name}.';
    R.thi    = thi;   R.phi = phi_;   R.wi = w_i;
    R.winfo  = winfo;
    R.Csca_raw = Csca;

    R.a1 = M(:, 1);   R.b1 = M(:, 2);
    R.a2 = M(:, 6);   R.a3 = M(:,11);
    R.b2 = M(:,12);   R.a4 = M(:,16);

    R.P11     = M(:, 1);
    R.P12_P11 = M(:, 2) ./ M(:,1);
    R.P22_P11 = M(:, 6) ./ M(:,1);
    R.P33_P11 = M(:,11) ./ M(:,1);
    R.P34_P11 = M(:,12) ./ M(:,1);
    R.P43_P11 = M(:,15) ./ M(:,1);
    R.P44_P11 = M(:,16) ./ M(:,1);

    % phase function normalised to <p11> = 1 over 4*pi (trapezoid in Theta)
    tr  = Theta*pi/180;
    h   = zeros(nT,1);
    if nT > 1
        d = diff(tr);
        h(1) = d(1)/2;  h(end) = d(end)/2;  h(2:end-1) = (d(1:end-1) + d(2:end))/2;
    end
    dOm   = 2*pi * h .* sin(tr);
    R.p11 = R.a1 / (sum(dOm .* R.a1) / sum(dOm));
    R.g   = sum(dOm .* R.a1 .* cos(tr)) / sum(dOm .* R.a1);

    vanish  = [3 4 7 8 9 10 13 14];
    R.asym  = max(abs(M(:,vanish)), [], 2) ./ abs(M(:,1));
    R.asym2 = max(abs(M(:,5) - M(:,2)), abs(M(:,15) + M(:,12))) ./ abs(M(:,1));

    if o.Verbose
        fprintf(['  incident set: %d of %d directions, Dist Type = %s ; ' ...
                 'weights: %s (exact to degree %g)\n'], ...
                nf, winfo.Ninc, winfo.label, winfo.method, winfo.degree);
        fprintf(['  done: %d files, %d Theta x %d azimuths, interp ''%s'' (%.1f s)\n' ...
                 '        g = %.5f    max asymmetry residual = %.2e\n'], ...
                nf, nT, nA, o.Interp, toc(t0), R.g, max(R.asym));
    end
end

% -------------------------------------------------------------------------
function G = local_grid(th, ph)
% Product-grid bookkeeping: unique theta / phi nodes (phi = 360 folded onto 0),
% node index per receiver row, multiplicity (for the phi = 0/360 duplicate),
% and periodic padding in phi for the interpolant.
    thr = round(th, 9);
    phr = round(mod(ph, 360), 9);
    phr(phr >= 360) = 0;

    G.thu = unique(thr);   G.nt = numel(G.thu);
    phu   = unique(phr);   G.np = numel(phu);

    if G.thu(1) > 1e-6 || G.thu(end) < 180 - 1e-6
        error('midas_mueller_orientavg_interp:thetaspan', ...
              'Receiver theta must span 0..180 deg (got %g..%g).', G.thu(1), G.thu(end));
    end
    gaps = diff([phu; phu(1) + 360]);
    if G.np < 4 || max(gaps) > 1.5*median(gaps)
        error('midas_mueller_orientavg_interp:phispan', ...
              'Receiver phi must cover a full turn with roughly even spacing.');
    end

    [~, it] = ismember(thr, G.thu);
    [~, ip] = ismember(phr, phu);
    G.lin   = sub2ind([G.nt G.np], it, ip);
    G.cnt   = accumarray(G.lin, 1, [G.nt*G.np 1]);
    if any(G.cnt == 0)
        error('midas_mueller_orientavg_interp:notgrid', ...
              'Receivers do not form a full (theta,phi) product grid.');
    end

    K     = min(3, G.np);
    G.pad = [G.np-K+1:G.np, 1:G.np, 1:K];
    G.phx = [phu(end-K+1:end) - 360; phu; phu(1:K) + 360];
end
