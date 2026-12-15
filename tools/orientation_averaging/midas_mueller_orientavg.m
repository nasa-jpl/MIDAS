function R = midas_mueller_orientavg(sim_dir, varargin)
%MIDAS_MUELLER_ORIENTAVG  Orientation-averaged Mueller matrix from a MIDAS run,
%                         on ADDA's scattering-angle axis theta = 0:1:180.
%
%   R = midas_mueller_orientavg(sim_dir)
%   R = midas_mueller_orientavg(sim_dir, 'Name', value, ...)
%
%   sim_dir : MIDAS simulation folder containing S_files\Smtable_*.dat
%
%   Options
%     'dTheta'   bin width in degrees                        (default 1)
%     'Method'   method tag in the file names                (default 'CBFM-E')
%     'Pattern'  full file glob, overrides 'Method'          (default '')
%     'Verbose'  progress printing                           (default true)
%     'MaxFiles' stop after N files (for a quick smoke test) (default Inf)
%     'Subset'   indices into the sorted file list, e.g. 1:2:974 for a
%                half-sample convergence test                (default all)
%     'DegTol'   |sin(Theta)| below which the scattering
%                plane is degenerate and the MIDAS (V,H)
%                basis is used unrotated                     (default 1e-9)
%     'RxWeights' 'auto' | 'grid' | 'lebedev' | 'equal' |
%                'product' | 'voronoi'  (see RECEIVER_WEIGHTS) (default 'auto')
%     'IncDirs'  IncScattDirs.dat to use                     (default
%                sim_dir\IncScattDirs.dat)
%     'IncWeights' 'auto' | 'lebedev' | 'equal' | 'product' |
%                'voronoi', or a numeric vector of weights for
%                the full incident list in file order
%                (see INCIDENT_WEIGHTS)                      (default 'auto')
%     'ExactEnds' replace the Theta = 0 and 180 bins by the exact
%                forward/backward values of every incidence,
%                taken from the extra receiver rows MIDAS writes
%                after the NRX grid rows (see FWBK_EXACT)    (default true)
%     'NAzEnds'  azimuth samples for those exact values      (default 72)
%
%   Receiver rows: only rows 1:NRX (the grid) are binned.  Rows after NRX are
%   the extra forward/backward receivers of all incidences; they are used
%   only for the exact end points.  Files without NRX in the header are
%   treated as grid-only, as before.
%
%   ------------------------------------------------------------------------
%   WHAT THIS DOES, AND WHY THERE IS NO ANGLE MAPPING IN IT
%
%   For a FIXED target, averaging over all orientations is identical to
%   averaging over all (incidence, scattering) pairs that share the same mutual
%   angle Theta:
%
%       int dR f(R n_i, R n_s)  ==  < f(n_i,n_s) >  over pairs with n_i.n_s = cosTheta
%
%   The dimensions match exactly -- n_i is 2 parameters, the azimuth of n_s
%   about n_i is 1 more, total 3 = dim SO(3) -- so a transmitter grid crossed
%   with a receiver grid is a COMPLETE orientation sample, not an approximation
%   to one.  And cos Theta = n_i . n_s is invariant under the MIDAS->ADDA frame
%   permutation, so the x-polar convention, the shape converter, the Euler
%   angles and alpha all drop out.  The Theta produced here IS ADDA's theta_s,
%   and the phi_s = 0 cut is the complete answer because the orientation-
%   averaged matrix is azimuthally symmetric about the incident direction.
%
%   The estimator is the weight-product mean inside each bin:
%
%       <M>(Theta_b) = sum_b w_i w_s M(i,s) / sum_b w_i w_s
%
%   w_i are the quadrature weights of the MIDAS incident set and w_s the
%   solid-angle weights of the receiver set.  Both sets are read from the
%   run's IncScattDirs.dat, and the rule follows its 'Dist Type': Lebedev
%   weights for 'lb' (any Lebedev size), equal weights for a spherical
%   t-design 'sd', product-grid weights for 'un'/'gl', spherical Voronoi
%   areas otherwise (INCIDENT_WEIGHTS, SPHERE_QUADRATURE_WEIGHTS).  Both are
%   needed: on a uniform (theta,phi) receiver grid w_s propto sin(theta_s),
%   and omitting it would weight the poles 37 times too heavily.
%
%   ------------------------------------------------------------------------
%   POLARIZATION BASIS
%
%   MIDAS reports S in the target-frame (V,H) = (theta-hat, phi-hat) basis at
%   both ends.  ADDA reports it in the per-direction scattering plane.  Each
%   (i,s) pair is therefore rotated into ITS OWN scattering plane before being
%   accumulated:
%
%       e_perp  = (n_i x n_s)/|n_i x n_s|            (= +phi-hat)
%       e_par_i = e_perp x n_i           e_par_s = e_perp x n_s
%       psi     = atan2( V.e_perp , V.e_par )      at each end
%       S_plane = Rot(psi_s) * S_VH * Rot(psi_i)'  ,  Rot = [c -s; s c]
%       S_BH    = D * S_plane * D ,  D = diag(1,-1)
%
%   S_VH = [Svv Shv; Svh Shh]: MIDAS names are incident-then-received.
%   The last step converts to Bohren & Huffman's e_perp = -phi-hat, which
%   flips S3 and S4 and hence the eight off-block Mueller elements; the six
%   block elements (P11 P12 P22 P33 P34 P44) do not depend on it.
%
%   S11 is the Frobenius norm and is invariant, so it would survive without
%   this.  Every other element would not: averaging them in the target-frame
%   basis produces a plausible-looking but wrong curve.
%
%   At Theta = 0 and 180 the scattering plane is undefined.  There the MIDAS
%   (V,H) basis is used unrotated, which is the ADDA-consistent choice: MIDAS's
%   V-hat and H-hat map exactly onto ADDA's incident-frame x' and y' under the
%   frame permutation (C is a rotation, so C*theta_hat_M = theta_hat_A).  Those
%   two bins still carry a convention caveat for the off-diagonal elements.
%
%   ------------------------------------------------------------------------
%   OUTPUT  R
%
%   .M is ROW-MAJOR, so column (r-1)*4+c holds the Mueller element P_rc:
%
%       P11 P12 P13 P14      col  1  2  3  4
%       P21 P22 P23 P24           5  6  7  8
%       P31 P32 P33 P34           9 10 11 12
%       P41 P42 P43 P44          13 14 15 16
%
%     .Theta      nb x 1   bin centres, 0:dTheta:180  == ADDA's theta_s
%     .M          nb x 16  averaged Mueller (raw MIDAS units), layout above
%     .M4         nb x 4 x 4  the same, as matrices
%     .P11        nb x 1   = M(:,1)
%     .P12_P11 .P22_P11 .P33_P11 .P34_P11 .P43_P11 .P44_P11
%                          the ratios, ready to plot.  -P12/P11 is the degree
%                          of linear polarization for unpolarized incidence.
%     .a1..a4,b1,b2          the same six in phaseMatrixElements.m naming
%                            (a1=P11 a2=P22 a3=P33 a4=P44 b1=P12 b2=P34)
%     .p11        nb x 1   phase function, normalised so that the
%                          solid-angle average of p11 over 4*pi is 1
%     .npair      nb x 1   pairs per bin      <- inspect these
%     .wsum       nb x 1   total weight per bin
%     .asym       max |element| of the eight that must vanish for a randomly
%                 oriented mirror-symmetric ensemble, relative to S11.  A
%                 correctness check: it should be small everywhere.
%     .asym2      residual of the two equalities S21 = S12 and S43 = -S34,
%                 relative to S11.  Same purpose.
%     .g          asymmetry parameter from the averaged curve
%     .Csca_raw   NTr x 1  per-incidence integral of S11 over the receiver
%                 sphere, in raw MIDAS units.  Compare its shape against
%                 Qidtable's Q_scat column: the ratio must be constant.
%     .thi,.phi,.wi          incident directions and their weights (sum 1)
%     .winfo      how w_i was obtained (INCIDENT_WEIGHTS info: .method,
%                 .type, .label, .degree, .w_all, .fortran_rule, ...)
%     .rxkind     which receiver weighting was used (RECEIVER_WEIGHTS)
%     .neff       nb x 1  effective number of incident directions contributing
%                 to each bin (participation ratio).  neff close to the number
%                 of transmitters means the bin really is an orientation
%                 average; neff of a few means it is not, whatever .npair says.
%     .reliable   nb x 1  logical, neff >= 25% of the incidences.  Plot only
%                 these, or at least mark the rest.
%     .files, .dTheta, .nRx
%
%   See also INCIDENT_WEIGHTS, READ_INCSCATTDIRS, READ_SMTABLE,
%            MUELLER_FROM_AMPL, RUN_MIDAS_ORIENTAVG.

    p = inputParser;
    p.addParameter('dTheta',  1,        @(x) isscalar(x) && x > 0);
    p.addParameter('Method',  'CBFM-E', @ischar);
    p.addParameter('Pattern', '',       @ischar);
    p.addParameter('Verbose', true,     @(x) islogical(x) || isnumeric(x));
    p.addParameter('MaxFiles', Inf,     @isscalar);
    p.addParameter('Subset',  [],       @isnumeric);   % indices into the sorted file list
    p.addParameter('DegTol',  1e-9,     @isscalar);
    p.addParameter('RxWeights', 'auto', @ischar);   % see RECEIVER_WEIGHTS
    p.addParameter('IncDirs',   '',     @ischar);
    p.addParameter('IncWeights', 'auto', @(x) ischar(x) || isnumeric(x));
    p.addParameter('ExactEnds', true,   @(x) islogical(x) || isnumeric(x));
    p.addParameter('NAzEnds',   72,     @(x) isscalar(x) && x >= 4);
    p.parse(varargin{:});
    o = p.Results;

    % ------------------------------- incident & scattering sets of the run
    if isempty(o.IncDirs), o.IncDirs = fullfile(sim_dir, 'IncScattDirs.dat'); end
    Dirs = read_incscattdirs(o.IncDirs);

    % ---------------------------------------------------------------- files
    if isempty(o.Pattern)
        o.Pattern = ['Smtable_*_' o.Method '.dat'];
    end
    L = dir(fullfile(sim_dir, 'S_files', o.Pattern));
    if isempty(L)
        error('midas_mueller_orientavg:nofiles', ...
              'No files matching %s under %s', o.Pattern, fullfile(sim_dir,'S_files'));
    end
    [~, ord] = sort({L.name});  L = L(ord);
    if ~isempty(o.Subset),    L = L(o.Subset);  end
    if isfinite(o.MaxFiles),  L = L(1:min(numel(L), o.MaxFiles));  end
    nf = numel(L);

    % ------------------------------------------------- receiver grid, once
    f1 = fullfile(L(1).folder, L(1).name);
    [~, ~, ~, th_all, ph_all, ~, N] = read_smtable(f1);   % N = NRX grid rows
    th_s = th_all(1:N);  ph_s = ph_all(1:N);
    [w_s, rxkind] = receiver_weights(th_s, ph_s, o.RxWeights, Dirs.sca);

    sumWs = sum(w_s);
    if abs(sumWs - 4*pi)/(4*pi) > 1e-3
        warning('midas_mueller_orientavg:wsum', ...
                'Receiver weights sum to %.6g, expected 4*pi = %.6g.', sumWs, 4*pi);
    end

    ns = [cosd(th_s), sind(th_s).*cosd(ph_s), sind(th_s).*sind(ph_s)];   % N x 3
    Vs = [-sind(th_s), cosd(th_s).*cosd(ph_s), cosd(th_s).*sind(ph_s)];  % N x 3

    % ------------------------------------------------------------- weights
    thi = zeros(nf,1);  phi_ = zeros(nf,1);
    for k = 1:nf
        fid = fopen(fullfile(L(k).folder, L(k).name), 'r');
        hdr = fgetl(fid);  fclose(fid);
        v   = str2double(regexp(hdr, '[-+]?\d*\.?\d+(?:[eEdD][-+]?\d+)?', 'match'));
        thi(k) = v(1);  phi_(k) = v(2);
    end
    % Weights of the whole incident set listed in IncScattDirs.dat, attached
    % to each file's own direction.  A subset (half-sample test) keeps each
    % direction's own weight, renormalised.
    [w_i, winfo] = incident_weights(Dirs, thi, phi_, 'IncWeights', o.IncWeights);
    if ~winfo.complete && isempty(o.Subset) && ~isfinite(o.MaxFiles)
        warning('midas_mueller_orientavg:incomplete', ...
                ['%d Smtable files for the %d incident directions listed in %s: ' ...
                 'the missing directions are simply left out of the average.'], ...
                nf, winfo.Ninc, o.IncDirs);
    end

    % ---------------------------------------------------------- accumulate
    nb    = round(180/o.dTheta) + 1;
    Theta = (0:o.dTheta:180).';
    sumM  = zeros(nb,16);
    wsum  = zeros(nb,1);
    wsq   = zeros(nb,1);          % for the effective-transmitter-count diagnostic
    npair = zeros(nb,1);
    Csca  = zeros(nf,1);
    Mf_k  = nan(nf,16);           % exact forward  Mueller, per incidence
    Mb_k  = nan(nf,16);           % exact backward Mueller, per incidence
    Sco_f = nan(nf,1);            % forward co-pol sum (optical theorem)

    t0 = tic;
    for k = 1:nf
        fk = fullfile(L(k).folder, L(k).name);
        [ti, pi_, ~, tsk, psk, S, nrxk] = read_smtable(fk);

        if nrxk ~= N || numel(tsk) ~= numel(th_all) || ...
           max(abs(tsk - th_all)) > 1e-9 || max(abs(psk - ph_all)) > 1e-9
            error('midas_mueller_orientavg:grid', ...
                  'Receiver rows of %s differ from the first file.', L(k).name);
        end

        if o.ExactEnds                                                % all rows
            F = fwbk_exact(ti, pi_, tsk, psk, S, o.NAzEnds);
            Mf_k(k,:) = F.Mf;   Mb_k(k,:) = F.Mb;   Sco_f(k) = F.Sco_f;
        end
        S = S(1:N,:);                                                 % grid rows only
        if abs(ti - thi(k)) > 1e-9 || abs(pi_ - phi_(k)) > 1e-9
            error('midas_mueller_orientavg:hdr', 'Header re-read mismatch in %s.', L(k).name);
        end

        ni = [cosd(ti), sind(ti)*cosd(pi_), sind(ti)*sind(pi_)];      % 1 x 3
        Vi = [-sind(ti), cosd(ti)*cosd(pi_), cosd(ti)*sind(pi_)];     % 1 x 3

        cosT = max(-1, min(1, ns * ni.'));                            % N x 1
        Tdeg = acosd(cosT);

        cr = [ni(2)*ns(:,3) - ni(3)*ns(:,2), ...                      % n_i x n_s
              ni(3)*ns(:,1) - ni(1)*ns(:,3), ...
              ni(1)*ns(:,2) - ni(2)*ns(:,1)];
        sT = sqrt(sum(cr.^2, 2));
        ok = sT > o.DegTol;

        ep  = zeros(N,3);
        ep(ok,:) = cr(ok,:) ./ sT(ok);                                % e_perp

        epi = [ep(:,2)*ni(3) - ep(:,3)*ni(2), ...                     % e_perp x n_i
               ep(:,3)*ni(1) - ep(:,1)*ni(3), ...
               ep(:,1)*ni(2) - ep(:,2)*ni(1)];
        eps_ = [ep(:,2).*ns(:,3) - ep(:,3).*ns(:,2), ...              % e_perp x n_s
                ep(:,3).*ns(:,1) - ep(:,1).*ns(:,3), ...
                ep(:,1).*ns(:,2) - ep(:,2).*ns(:,1)];

        psi_i = zeros(N,1);  psi_s = zeros(N,1);
        psi_i(ok) = atan2(ep(ok,:)*Vi.',      sum(epi(ok,:) .* Vi, 2));
        psi_s(ok) = atan2(sum(ep(ok,:) .* Vs(ok,:), 2), ...
                          sum(eps_(ok,:) .* Vs(ok,:), 2));
        % ~ok : degenerate forward/backward, psi = 0 -> use (V,H) unrotated

        ci = cos(psi_i);  si = sin(psi_i);
        cs = cos(psi_s);  ss = sin(psi_s);

        % Jones matrix J = [a b; c d] maps (Ei_V,Ei_H) -> (Es_V,Es_H).  MIDAS
        % names are incident-then-received (Svh = V in, H out), so the
        % off-diagonals are J(1,2) = Shv = S(:,3) and J(2,1) = Svh = S(:,2).
        a = S(:,1);  b = S(:,3);  c = S(:,2);  d = S(:,4);            % Svv Shv Svh Shh
        r1 = cs.*a - ss.*c;   r2 = cs.*b - ss.*d;                     % Rot(psi_s)*S
        r3 = ss.*a + cs.*c;   r4 = ss.*b + cs.*d;

        S2 = r1.*ci - r2.*si;                                         % ... *Rot(psi_i)'
        S3 = r1.*si + r2.*ci;
        S4 = r3.*ci - r4.*si;
        S1 = r3.*si + r4.*ci;

        % The rotation above lands in (e_par, +phi-hat).  Bohren & Huffman use
        % e_perp = -phi-hat at both ends, i.e. D*S*D with D = diag(1,-1):
        % S3 and S4 change sign.  This also holds in the degenerate bins,
        % where (V,H) = (x', y') and BH's e_perp at phi = 0 is -y'.
        S3 = -S3;   S4 = -S4;

        Mk = mueller_from_ampl(S1, S2, S3, S4);                       % N x 16

        Csca(k) = sum(w_s .* Mk(:,1));

        bidx = min(max(round(Tdeg / o.dTheta) + 1, 1), nb);
        W    = w_i(k) * w_s;
        B    = sparse(bidx, (1:N).', W, nb, N);

        ck    = B * ones(N,1);          % this transmitter's weight, per bin
        sumM  = sumM  + B * Mk;
        wsum  = wsum  + ck;
        wsq   = wsq   + ck.^2;
        npair = npair + accumarray(bidx, 1, [nb 1]);

        if o.Verbose && (mod(k, 50) == 0 || k == nf)
            fprintf('  %4d/%d files  (%.1f s)\n', k, nf, toc(t0));
        end
    end

    % ------------------------------------------------------------- results
    M = sumM ./ wsum;
    M(wsum == 0, :) = NaN;

    % exact end points: weighted average (w_i) of each incidence's own
    % forward / backward value -- only if EVERY incidence has one (a partial
    % average would be biased), and only if the bins are centred on 0 / 180
    R.M_bin_ends = M([1 nb], :);                % the binned values, for comparison
    endExact     = [false false];
    if o.ExactEnds
        ends = {Mf_k, Mb_k};  binI = [1 nb];  binT = [0 180];  nm = {'forward','backward'};
        for e = 1:2
            miss = sum(~isfinite(ends{e}(:,1)));
            if abs(Theta(binI(e)) - binT(e)) > 1e-9
                continue
            elseif miss > 0
                warning('midas_mueller_orientavg:noexact', ...
                        ['%d of %d incidences have no %s row (older files, or ' ...
                         'Smtable written without the extra receivers): Theta = %g ' ...
                         'stays the binned value.'], miss, nf, ...
                        nm{e}, binT(e));
            else
                M(binI(e), :) = w_i.' * ends{e};     % sum(w_i) = 1
                endExact(e)   = true;
            end
        end
    end

    R.Theta  = Theta;
    R.M      = M;
    R.M4     = permute(reshape(M.', 4, 4, nb), [3 2 1]);   % nb x 4 x 4
    R.npair  = npair;
    R.wsum   = wsum;
    R.dTheta = o.dTheta;
    R.nRx    = N;
    R.rxkind = rxkind;
    R.files  = {L.name}.';
    R.thi    = thi;   R.phi = phi_;   R.wi = w_i;
    R.winfo  = winfo;
    R.Csca_raw = Csca;
    R.Mf_k     = Mf_k;   R.Mb_k = Mb_k;   R.Sco_f = Sco_f;   % per-incidence exact ends
    R.endExact = endExact;                                % [Theta=0, Theta=180] replaced?

    % M is ROW-MAJOR: column (r-1)*4+c is the Mueller element P_rc.
    %     P11 P12 P13 P14        col   1   2   3   4
    %     P21 P22 P23 P24              5   6   7   8
    %     P31 P32 P33 P34              9  10  11  12
    %     P41 P42 P43 P44             13  14  15  16
    %
    % six independent elements, phaseMatrixElements.m naming
    R.a1 = M(:, 1);   R.b1 = M(:, 2);                      % P11, P12
    R.a2 = M(:, 6);   R.a3 = M(:,11);                      % P22, P33
    R.b2 = M(:,12);   R.a4 = M(:,16);                      % P34, P44

    % ...and the same six as ratios, ready to plot.  P43 and P34 are each taken
    % from the data rather than one derived from the other, so P43 + P34 stays
    % a live consistency check (it is part of .asym2).
    R.P11     = M(:, 1);
    R.P12_P11 = M(:, 2) ./ M(:,1);
    R.P22_P11 = M(:, 6) ./ M(:,1);
    R.P33_P11 = M(:,11) ./ M(:,1);
    R.P34_P11 = M(:,12) ./ M(:,1);
    R.P43_P11 = M(:,15) ./ M(:,1);
    R.P44_P11 = M(:,16) ./ M(:,1);

    % phase function, normalised to <p11> = 1 over 4*pi
    dOm  = 2*pi * o.dTheta*pi/180 .* sind(Theta);
    dOm([1 end]) = dOm([1 end]) / 2;
    good = isfinite(R.a1);
    if ~all(good)
        warning('midas_mueller_orientavg:emptybins', ...
                '%d of %d bins are empty; normalisation uses the rest.', ...
                sum(~good), nb);
    end
    norm  = sum(dOm(good) .* R.a1(good)) / sum(dOm(good));
    R.p11 = R.a1 / norm;
    R.g   = sum(dOm(good) .* R.a1(good) .* cosd(Theta(good))) ...
          / sum(dOm(good) .* R.a1(good));

    % the eight elements that must vanish for a randomly oriented,
    % mirror-symmetric ensemble (the block form is
    %   [a1 b1 0 0; b1 a2 0 0; 0 0 a3 b2; 0 0 -b2 a4])
    vanish  = [3 4 7 8 9 10 13 14];                        % S13 S14 S23 S24 S31 S32 S41 S42
    R.asym  = max(abs(M(:,vanish)), [], 2) ./ abs(M(:,1));
    R.asym2 = max(abs(M(:,5) - M(:,2)), abs(M(:,15) + M(:,12))) ./ abs(M(:,1));  % S21=S12, S43=-S34

    % ------------------------------------------------------- bin reliability
    %
    % Pair COUNT is not the thing to watch.  What matters is how many distinct
    % incident directions actually contribute to a bin: a bin fed by a handful
    % of transmitters is not an orientation average of anything, however many
    % pairs it holds.  neff is the participation ratio of the per-transmitter
    % weight within each bin, so neff = nf means all incidences contribute
    % evenly and neff = 3 means three of them dominate.
    %
    % Two ways this goes wrong in practice:
    %   - Near Theta = 0 and 180 the bin is a thin annulus around each
    %     transmitter direction.  With a receiver grid coarser in azimuth than
    %     the bin width, only transmitters that happen to align with a receiver
    %     node land in it -- and for a Lebedev incident set those are exactly
    %     the high-symmetry directions, the least representative ones.
    %   - If the receiver set is the SAME Lebedev rule as the incident set,
    %     both share the octahedral group, so the pairwise angles collapse onto
    %     a degenerate discrete set instead of spreading smoothly over Theta.
    %     Bins come out empty or dominated by a few orbits.  Use a uniform
    %     (theta,phi) receiver grid for this calculation.
    R.neff     = wsum.^2 ./ max(wsq, realmin);
    R.reliable = isfinite(M(:,1)) & (R.neff >= 0.25*nf);
    exI = [1 nb];  exI = exI(endExact);           % exact end points: every
    R.neff(exI)     = nf;                         % incidence contributes once
    R.reliable(exI) = true;

    nbad = sum(~R.reliable);
    if nbad > 0
        warning('midas_mueller_orientavg:sampling', ...
                ['%d of %d bins are poorly sampled (neff < %.0f of %d ' ...
                 'incidences), including Theta = %s deg. Check R.reliable ' ...
                 'and R.neff before trusting those points.'], ...
                nbad, nb, 0.25*nf, nf, ...
                strjoin(string(Theta(~R.reliable).'), ', '));
    end

    if o.Verbose
        fprintf(['  incident set: %d of %d directions, Dist Type = %s ; ' ...
                 'weights: %s (exact to degree %g)\n'], ...
                nf, winfo.Ninc, winfo.label, winfo.method, winfo.degree);
        fprintf('  receiver weighting: %s ; reliable bins %d/%d ; min neff %.0f\n', ...
                rxkind, sum(R.reliable), nb, min(R.neff));
        fprintf(['  done: %d files x %d receivers = %.2fM pairs in %.1f s\n' ...
                 '        sum(w_i) = %.12g   sum(w_s) = %.6g  (4pi = %.6g)\n' ...
                 '        g = %.5f    max asymmetry residual = %.2e\n'], ...
                nf, N, nf*N/1e6, toc(t0), sum(w_i), sumWs, 4*pi, ...
                R.g, max(R.asym(isfinite(R.asym))));
    end
end
